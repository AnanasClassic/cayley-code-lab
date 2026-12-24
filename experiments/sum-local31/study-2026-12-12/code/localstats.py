from localplan import methods,label,design
from panostats import load,ci,write,weight
from neightune import check_counter
import json,numpy as np
from statistics import mean
from math import comb,log2
from pathlib import Path
def data(H,r,p):
    m=r['method'];x=[int(v)for v in m[2:].split('-')];q,small,rounds,cap,frac,pad,rule,g,c,t,fifo,keep,a,s,z=x
    h=r['name'];K=H[h]['k'];n=H[h]['n'];ctr=r['counts'];T=ctr['record'];steps=p['seconds']
    def fetch(what):return next(z[2:]for z in T if z[:2]==['F',what])
    cell=fetch('local')
    v,d,it,b,f,passes,found,ind,local,rank,closure,fixed,mobile,left,live,k,res,cycles,prep,swaps=map(int,cell[:-1]);start=float(cell[-1])
    assert (d,it,b,f)==(small,rounds,cap,frac)and v==(q if closure else 0)
    assert 0<=ind<=min(found,n-K)and 0<=rank<=local<=n and fixed==min(rank,(cap*K+50)//100,K-12)
    assert mobile==K-fixed and left==(fixed*frac+50)//100 and k==mobile+left
    assert 0<=fixed<=closure and live==n-closure-mobile and res==(live if live>=80 and not left else n-K)
    if v:
        assert (passes==rounds or passes==4) and swaps+prep==ctr['swaps']
        assert cycles==(ctr['bases']+2047)//2048
        if q!=3 and fixed==rank:assert closure>=local
    else:assert cycles==prep==swaps==0 and k==K and live==n-K
    path,trace,valid,tau,B,L,u=map(int,fetch('m'))
    P,G2,G3,G4=map(int,fetch('grade'))
    assert P==pad==3 and G2+G3+G4==ctr['checks']-K*(K+1)//2
    arg='a-'+'-'.join(map(str,x[6:]))
    check_counter({h:{'k':k}},{**r,'method':arg})
    Q=comb(k-L,2);M=comb(L,2)
    assert B==2**min(16,max(6,round(log2(M*a/100))))
    assert ctr['chosen']=='t'+m[1:]
    events=[z for z in T if z[0]=='U'];assert len(events)==len(r['events'])
    nav=iter(z for z in T if z[:2]==['F','nav'])
    history=[]
    for z,(u,y,ids)in zip(events,r['events']):
        _,time,wt,d,bs,cc,*_=z;bb=int(bs);cc=int(cc)
        assert float(time)==u and int(wt)==y and cc<=ctr['checks'] and bb<=ctr['bases']
        if bb:
            i,j,i0,j0,progress=map(int,next(nav)[2:])
            assert (i,j)==(bb,cc) and L<=j0<i0<k and 2<=int(d)<=4
            assert progress==(1<<g)*((bb-1)*Q+comb(i0-L,2)+j0-L+1)
        else:
            assert cc<=K*(K+1)//2
            progress=0
        assert not history or history[-1][1]<cc and history[-1][2]<=progress
        history.append((bb,cc,progress,y,ids))
    # The terminal basis may straddle the deadline in development mode.
    # Code::output then suppresses W,U. Never promote an untimed F nav.
    stray=list(nav)
    if stray:
        assert steps<1 and r['wall']>=steps
        assert all(int(x[2])==ctr['bases'] and int(x[3])<=ctr['checks'] for x in stray)
    z=dict(name=h,family=H[h]['family'],n=n,k=K,seed=r['seed'],method=m,job=r['job'],cpu=r['cpu'],wall=weight(r,steps),
           early=weight(r,min(.25,steps/2)),bases_s=ctr['bases']/r['wall'],calls=ctr['checks']/r['wall'],
           speed=ctr['quick']/r['wall'],M=M,Q=Q,g2=G2,g3=G3,g4=G4,B=B,
           scheme=q,active=v,requested=rounds,passes=passes,small=small,cap=cap,fraction=frac,found=found,independent=ind,
           local=local,rank=rank,closure=closure,fixed=fixed,mobile=mobile,kept=left,live=live,k_eff=k,r_eff=res,
           prep=prep,swaps=swaps,start=start,cycles=cycles,elapsed=r['wall'])
    if steps>=1:
        u,q,w,t=fetch('goals');u=int(u);q=int(q);w=int(w)
        chunk=64*comb(K-K//2,2)
        assert q==100000000 and w==25000+K*(K+1)//2 and u==4*((q+chunk-1)//chunk)and float(t)==steps
        assert ctr['bases']>=u and ctr['checks']>=w and ctr['quick']>=q
        z.update(bases=min(y for i,j,x,y,_ in history if i<=u),probes=min(y for i,j,x,y,_ in history if x<=q),
                 checks=min(y for i,j,x,y,_ in history if j<=w),s1=weight(r,1.),s01=weight(r,.1))
    z['untimed_final_records']=len(stray)
    return z,(ctr['bases'],history)
def dev():
    l='localdev';p,H,M,S,rows=load(l);D=design();assert set(D.values())==set(M)and len(rows)==11856
    rec=[data(H,x,p)[0]for x in rows];write(l+'-runs',rec)
    out=[];win={};by={(v['name'],v['seed'],v['method']):v for v in rec}
    for tag,m in D.items():
        r=[by[x,s,m]for x in H for s in S];z=r[0]
        u=dict(tag=tag,kernel=tag[0],method=m,primary=mean(100*x['wall']/x['n']for x in r),
                early=mean(100*x['early']/x['n']for x in r),wt=mean(x['wall']for x in r))
        u.update({k:mean(x[k]for x in r)for k in ('scheme','small','requested','cap','fraction','rank','closure','fixed','k_eff','r_eff','start','bases_s','calls','speed')})
        out.append(u)
    out.sort(key=lambda t:(t['primary'],t['early'],t['tag']))
    for group in ('all','B','V','D','G'):
        r=[x for x in out if group=='all'or x['kernel']==group]
        a=win[group]={}
        for key in ('plain','random','all-sig','row0','row25','row50','row75','row100','limit','short'):
            best=next(x for x in r if x['tag'][2:].startswith(key));a[key]=best['method']
            print(group,key,best['tag'],round(best['wt'],3),round(best['primary'],5),round(best['speed']/1e6))
        if group!='all':continue
        for key in dict.fromkeys(t[2:]for t in D):
            f=[v for v in r if v['tag'][2:]==key]
            print('avg',key,*[round(mean(z[j]for z in f),5)for j in ('primary','wt','fixed','k_eff','start')])
    write(l+'-rank',out);Path('tables/localdev-winners.json').write_text(json.dumps(win,indent=2)+'\n')
if __name__=='__main__':dev()
