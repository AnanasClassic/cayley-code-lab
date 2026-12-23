from duoplan import methods,label,design
from blendholdstats import measurements
from panostats import load,ci,write,weight
import json,numpy as np
from statistics import mean
from math import comb,log2
from neightune import address
from pathlib import Path
def data(H,r,p):
    m=r['method'];x=[int(v)for v in m[2:].split('-')];d,pad,rule,g,c,t,fifo,keep,a,s,z=x
    h=r['name'];k=H[h]['k'];n=H[h]['n'];ctr=r['counts'];T=ctr['record'];steps=p['seconds']
    def fetch(what):return next(z[2:]for z in T if z[:2]==['F',what])
    D,N,par=map(int,fetch('duo'))
    path,trace,valid,tau,B,L,u=map(int,fetch('m'))
    assert L==min(256,k*s//100) and t==tau and u==64
    P,G2,G3,G4=map(int,fetch('grade'))
    assert P==pad and G2+G3+G4==ctr['checks']-k*(k+1)//2
    b,f,*addr=map(int,fetch('addr'))
    assert D==d and rule==1 and N==B*(1+int(d>0))
    assert f==1<<(g-c)and B==1<<(b+c) and B==2**min(16,max(6,round(log2(comb(L,2)*a/100))))
    assert par==(b-(f//2-1)if d==2 else 1 if d==4 else 0)
    codes=address(b,f,1);y=codes[:f//2]
    want=codes if d<=1 else y+[i^(bool(par)<<(b-1))for i in y]
    assert addr==want and (not d or (n-k>=2*b+64 and f>=2))
    M=comb(L,2)*(1+int(d>0));Q=comb(k-L,2)
    assert ctr['inserts']==M*ctr['bases'] and ctr['queries']==Q*ctr['bases']and ctr['quick']==ctr['queries']*2**g
    assert ctr['chosen']=='j'+m[1:]
    z=dict(name=h,family=H[h]['family'],n=n,k=k,seed=r['seed'],method=m,job=r['job'],cpu=r['cpu'],wall=weight(r,steps),
           early=weight(r,min(.25,steps/2)),bases_s=ctr['bases']/r['wall'],checks_s=ctr['checks']/r['wall'],
           quick_s=ctr['quick']/r['wall'],M=M,Q=Q,g2=G2,g3=G3,g4=G4,h=b,capacity=1<<c,addresses=f,hard=H[h]['r'],mode=d,
           B=B,slots=N,split=s,elapsed=r['wall'])
    if steps<1:return z
    # After validating both physical banks, reuse the single query ordinal accounting.
    u='b'+m[3:]
    C={**ctr,'chosen':u,'inserts':comb(L,2)*ctr['bases'],'record':[x if x[:2]!=['F','addr']else x[:4]+list(map(str,codes))for x in T]}
    v,trace=measurements(p,H,{**r,'method':u,'counts':C})
    assert v['wall']==z['wall']
    return {**v,**z},trace
def dev():
    l='duodev';p,H,M,S,rows=load(l);D=design();assert set(D.values())==set(M)and len(rows)==23040
    rec=[data(H,x,p)for x in rows];write(l+'-runs',rec)
    out=[];win={};by={(v['name'],v['seed'],v['method']):v for v in rec}
    for tag,m in D.items():
        r=[by[x,s,m]for x in H for s in S];z=r[0]
        u=dict(tag=tag,kernel=tag[0],method=m,primary=mean(100*x['wall']/x['n']for x in r),
                early=mean(100*x['early']/x['n']for x in r),wt=mean(x['wall']for x in r))
        u.update({k:mean(x[k]for x in r)for k in ('mode','addresses','capacity','split','bases_s','checks_s','quick_s','M','Q','B','slots')})
        out.append(u)
    out.sort(key=lambda t:(t['primary'],t['early'],t['tag']))
    for group in ('A','D','P','I'):
        r=[x for x in out if x['kernel']==group]
        a=win[group]={}
        for d in (0,1,2,8):
            f=[v for v in r if d==0 or v['addresses']==d]
            if not f:continue
            best=f[0];a[str(d)]=best['method']
            print(group,d,best['tag'],round(best['wt'],3),round(best['primary'],5),round(best['quick_s']/1e6),'avg',round(mean(z['primary']for z in f),5))
    write(l+'-rank',out);Path('tables/duodev-winners.json').write_text(json.dumps(win,indent=2)+'\n')
if __name__=='__main__':dev()
