from mirrorplan import methods,label,design
from panostats import load,ci,write,weight
import json,numpy as np
from statistics import mean
from math import comb,log2
from neightune import check_counter
from pathlib import Path
def data(H,r,p):
    m=r['method'];x=[int(v)for v in m[2:].split('-')];q,use,margin,mn,pad,rule,g,c,t,fifo,keep,a,s,z=x
    h=r['name'];K=H[h]['k'];n=H[h]['n'];ctr=r['counts'];T=ctr['record'];steps=p['seconds']
    def fetch(what):return next(z[2:]for z in T if z[:2]==['F',what])
    v,w,u,mm,cov,u0,u1,u2,a0,a1,a2,a3=map(int,fetch('tails'))
    assert (q,use,margin,mn)==(v,w,u,mm)
    bases=ctr['bases'];assert u0+u1+u2==bases and 32*bases<=cov<=64*bases
    assert a0>=a3 and a1>=a2
    if not q:assert u0==bases and cov==64*bases
    if q!=2:assert u2==0 and a2+a3==0
    if use==0:assert a1+a2+a3==0
    if use<3:assert a3==0
    if use<2:assert a2==0
    path,trace,valid,tau,B,L,u=map(int,fetch('m'))
    P,G2,G3,G4,G5,G6=map(int,fetch('grade'))
    assert P==pad==3 and G2+G3+G4+G5+G6==ctr['checks']-K*(K+1)//2==a0+a1+a2+a3
    assert G6<=a3 and G5+G6<=a1+a2+a3
    arg='a-'+'-'.join(map(str,x[5:]));check_counter(H,{**r,'method':arg})
    Q=comb(K-L,2);M=comb(L,2)
    assert B==2**min(16,max(6,round(log2(M*a/100))))
    assert ctr['chosen']=='y'+m[1:]
    events=[z for z in T if z[0]=='U'];assert len(events)==len(r['events'])
    nav=iter(z for z in T if z[:2]==['F','nav'])
    history=[]
    for z,(u,y,ids)in zip(events,r['events']):
        _,time,wt,d,bs,cc,*_=z;bb=int(bs);cc=int(cc)
        assert float(time)==u and int(wt)==y and cc<=ctr['checks'] and bb<=ctr['bases']
        if bb:
            i,j,i0,j0,progress,ab,anti=map(int,next(nav)[2:])
            assert (i,j)==(bb,cc) and L<=j0<i0<K and 2<=int(d)-ab.bit_count()<=4
            assert 0<=ab<=use and ab<(1<<anti) and 0<=anti<=q
            assert progress==(1<<g)*((bb-1)*Q+comb(i0-L,2)+j0-L+1)
        else:
            assert cc<=K*(K+1)//2
            progress=ab=0
        assert not history or history[-1][1]<cc and history[-1][2]<=progress
        history.append((bb,cc,progress,y,ids,ab))
    # The terminal basis may straddle the deadline in development mode.
    # Code::output then suppresses W,U. Never promote an untimed F nav.
    stray=list(nav)
    if stray:
        assert steps<1 and r['wall']>=steps
        assert all(int(x[2])==ctr['bases'] and int(x[3])<=ctr['checks'] for x in stray)
    z=dict(name=h,family=H[h]['family'],n=n,k=K,seed=r['seed'],method=m,job=r['job'],cpu=r['cpu'],wall=weight(r,steps),
           early=weight(r,min(.25,steps/2)),bases_s=bases/r['wall'],calls=ctr['checks']/r['wall'],
           speed=ctr['quick']/r['wall'],M=M,Q=Q,g2=G2,g3=G3,g4=G4,g5=G5,g6=G6,B=B,
           scheme=q,use=use,margin=margin,minimum=mn,tau=t,observed=cov/bases,plain=u0/bases,dual=u2/bases,
           extended=(a1+a2+a3)/max(1,a0+a1+a2+a3),low=a0,alt=a1,alt2=a2,four=a3,elapsed=r['wall'],
           last=int(history[-1][-1]>0))
    if steps>=1:
        u,q,w,t=fetch('goals');u=int(u);q=int(q);w=int(w)
        chunk=64*comb(K-K//2,2)
        assert q==400000000 and w==200000+K*(K+1)//2 and u==4*((q+chunk-1)//chunk)and float(t)==steps
        assert ctr['bases']>=u and ctr['quick']>=q and ctr['checks']>=w
        z.update(bases=min(y for i,j,x,y,*_ in history if i<=u),probes=min(y for i,j,x,y,*_ in history if x<=q),
                 checks=min(y for i,j,x,y,*_ in history if j<=w),s1=weight(r,1.),s01=weight(r,.1))
    z['untimed_final_records']=len(stray)
    return z,(bases,history)
def dev():
    l='mirrordev';p,H,M,S,rows=load(l);D=design();assert set(D.values())==set(M)and len(rows)==25920
    rec=[data(H,x,p)[0]for x in rows];write(l+'-runs',rec)
    out=[];win={};by={(v['name'],v['seed'],v['method']):v for v in rec}
    for tag,m in D.items():
        r=[by[x,s,m]for x in H for s in S];z=r[0]
        u=dict(tag=tag,kernel=tag.split('-')[0],method=m,primary=mean(100*x['wall']/x['n']for x in r),
                early=mean(100*x['early']/x['n']for x in r),wt=mean(x['wall']for x in r))
        u.update({k:mean(x[k]for x in r)for k in ('scheme','use','margin','minimum','tau','observed','plain','dual','extended','last','speed','calls')})
        out.append(u)
    out.sort(key=lambda t:(t['primary'],t['early'],t['tag']))
    for group in ('base','one','two','all','short','cheap'):
        r=[x for x in out if x['kernel']==group]
        best=r[0];win[group]=best['method']
        print(group,best['tag'],round(best['wt'],3),round(best['primary'],5),round(best['speed']/1e6),'avg',round(mean(z['primary']for z in r),5))
        for t in (17,18,19):
            g=[v for v in r if v['tau']==t]
            print(group,t,*[round(mean(z[k]for z in g),4)for k in ('primary','wt','observed','dual','extended','last')])
    write(l+'-rank',out);Path('tables/mirrordev-winners.json').write_text(json.dumps(win,indent=2)+'\n')
if __name__=='__main__':dev()
