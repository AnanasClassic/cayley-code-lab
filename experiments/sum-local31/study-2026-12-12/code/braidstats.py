from braidplan import methods,label,design
from blendholdplan import configure
from panostats import load,ci,write,weight
import json,numpy as np
from statistics import mean
from math import comb,log2
from pathlib import Path
def data(H,r,p):
    m=r['method'];x=[int(v)for v in m[2:].split('-')];v,e,pr,o,pad,rule,g,c,t,fifo,keep,a,s,z=x
    h=r['name'];k=H[h]['k'];n=H[h]['n'];ctr=r['counts'];T=ctr['record'];steps=p['seconds']
    def fetch(what):return next(z[2:]for z in T if z[:2]==['F',what])
    V,E,PR,O,M,Q,extra,g1,cancel=map(int,fetch('mix'))
    assert (V,E,PR,O)==(v,e,pr,o)
    path,trace,valid,tau,B,L,u=map(int,fetch('m'))
    assert L==min(256,k*s//100) and t==tau and u==64
    P,G2,G3,G4=map(int,fetch('grade'))
    assert P==pad and g1+G2+G3+G4==ctr['checks']-k*(k+1)//2 and cancel<=g1+G2
    assert (v or not cancel) and g1<=cancel
    X=L-1;Y=k-L-1;A,Y1=(min(Y,256-L),X)if v%2 else (X,Y)
    assert pad==3 and extra==((A*e+50)//100)*Y1
    assert M==comb(L,2)+extra*(v%2) and Q==comb(k-L,2)+extra*(v%2==0)
    assert ctr['inserts']==M*ctr['bases'] and ctr['queries']==Q*ctr['bases']and ctr['quick']==ctr['queries']*2**g
    assert B==2**min(16,max(6,round(log2(M*a/100))))
    assert ctr['chosen']=='v'+m[1:]
    events=[z for z in T if z[0]=='U'];assert len(events)==len(r['events'])
    nav=iter(z for z in T if z[:2]==['F','nav'])
    history=[]
    for z,(u,y,ids)in zip(events,r['events']):
        _,time,wt,d,bs,cc,*_=z;bb=int(bs);cc=int(cc)
        assert float(time)==u and int(wt)==y and cc<=ctr['checks'] and bb<=ctr['bases']
        if bb:
            i,j,i0,j0,progress=map(int,next(nav)[2:])
            assert (i,j)==(bb,cc) and 0<=i0<k and 0<=j0<k and i0!=j0
            rank=(progress>>g)-(bb-1)*Q
            assert 0<rank<=Q and progress%(1<<g)==0 and 1<=int(d)<=4
        else:progress=0
        assert not history or history[-1][1]<cc and history[-1][2]<=progress
        history.append((bb,cc,progress,y,ids))
    assert next(nav,None)==None
    z=dict(name=h,family=H[h]['family'],n=n,k=k,seed=r['seed'],method=m,job=r['job'],cpu=r['cpu'],wall=weight(r,steps),
           early=weight(r,min(.25,steps/2)),bases_s=ctr['bases']/r['wall'],checks_s=ctr['checks']/r['wall'],
           quick_s=ctr['quick']/r['wall'],M=M,Q=Q,cancel=cancel/max(1,g1+G2+G3+G4),g1=g1,g2=G2,g3=G3,g4=G4,extra=extra,B=B,
           direction=v,fraction=e,rotate=o,priority=pr,split=s,elapsed=r['wall'])
    if steps>=1:
        u,q,w,t=fetch('goals');u=int(u);q=int(q);w=int(w)
        chunk=64*comb(k-k//2,2)
        assert q==400000000 and w==200000+k*(k+1)//2 and u==4*((q+chunk-1)//chunk)and float(t)==steps
        assert ctr['bases']>=u and ctr['checks']>=w and ctr['quick']>=q
        z.update(bases=min(y for i,j,x,y,_ in history if i<=u),probes=min(y for i,j,x,y,_ in history if x<=q),
                 checks=min(y for i,j,x,y,_ in history if j<=w),s1=weight(r,1.),s01=weight(r,.1))
    return z,(ctr['bases'],history)
def dev():
    l='braiddev';p,H,M,S,rows=load(l);D=design();assert set(D.values())==set(M)and len(rows)==19200
    rec=[data(H,x,p)[0]for x in rows];write(l+'-runs',rec)
    out=[];win={};by={(v['name'],v['seed'],v['method']):v for v in rec}
    for tag,m in D.items():
        r=[by[x,s,m]for x in H for s in S];z=r[0]
        u=dict(tag=tag,kernel=tag[0],method=m,primary=mean(100*x['wall']/x['n']for x in r),
                early=mean(100*x['early']/x['n']for x in r),wt=mean(x['wall']for x in r))
        u.update({k:mean(x[k]for x in r)for k in ('direction','fraction','rotate','priority','split','bases_s','checks_s','quick_s','cancel','M','Q','extra')})
        out.append(u)
    out.sort(key=lambda t:(t['primary'],t['early'],t['tag']))
    for group in ('all','B','V','D','G'):
        r=[x for x in out if group=='all'or x['kernel']==group]
        a=win[group]={}
        for d in range(5):
            best=next(x for x in r if x['direction']==d);a[str(d)]=best['method']
            print(group,d,best['tag'],round(best['wt'],3),round(best['primary'],5),round(best['cancel'],5),round(best['quick_s']/1e6))
        if group!='all':continue
        for d in (1,2):
            for e in (15,35,60,100):
                f=[v for v in r if v['direction']==d and v['fraction']==e]
                b=[v for v in r if v['direction']==0 and (v['split']==(42 if v['kernel']=='B'else 50))]
                print('avg',d,e,np.round([mean(z['primary']for z in vv)for vv in(f,b)],4))
    write(l+'-rank',out);Path('tables/braiddev-winners.json').write_text(json.dumps(win,indent=2)+'\n')
if __name__=='__main__':dev()
