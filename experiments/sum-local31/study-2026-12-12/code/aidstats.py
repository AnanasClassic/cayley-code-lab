from aidplan import methods,label,design
from blendholdstats import measurements
from blendtune import grades
from panostats import load,ci,write,weight
import json,numpy as np
from statistics import mean
from math import comb,log2
from neightune import address
from pathlib import Path
def data(H,r,p):
    m=r['method'];x=[int(v)for v in m[2:].split('-')];d,bonus,pad,rule,g,c,t,fifo,keep,a,s,z=x
    h=r['name'];k=H[h]['k'];n=H[h]['n'];ctr=r['counts'];T=ctr['record'];steps=p['seconds']
    def fetch(what):return next(z[2:]for z in T if z[:2]==['F',what])
    assert (d,bonus)==tuple(map(int,fetch('aid')))
    path,trace,valid,tau,B,L,u=map(int,fetch('m'))
    assert L==min(256,k*s//100) and t==tau and u==64
    b,f,*addr=map(int,fetch('addr'))
    assert rule==1 and keep==0 and pad==3
    assert f==1<<(g-c)and B==1<<(b+c) and B==2**min(16,max(6,round(log2(comb(L,2)*a/100))))
    assert ctr['chosen']=='a'+m[1:]
    u='b-'+'-'.join(map(str,x[2:]))
    v={**r,'method':u,'counts':{**ctr,'chosen':u}}
    G2,G3,G4,last=grades(H,v)
    z=dict(name=h,family=H[h]['family'],n=n,k=k,seed=r['seed'],method=m,job=r['job'],cpu=r['cpu'],wall=weight(r,steps),
           early=weight(r,min(.25,steps/2)),bases_s=ctr['bases']/r['wall'],checks_s=ctr['checks']/r['wall'],
           quick_s=ctr['quick']/r['wall'],M=comb(L,2),Q=comb(k-L,2),g2=G2,g3=G3,g4=G4,h=b,capacity=1<<c,addresses=f,hard=H[h]['r'],mode=d,
           B=B,bonus=bonus,threshold=t,split=s,elapsed=r['wall'],last=last)
    if steps<1:return z
    out,trace=measurements(p,H,v)
    assert out['wall']==z['wall']
    return {**out,**z},trace
def dev():
    l='aiddev';p,H,M,S,rows=load(l);D=design();assert set(D.values())==set(M)and len(rows)==17280
    rec=[data(H,x,p)for x in rows];write(l+'-runs',rec)
    out=[];win={};by={(v['name'],v['seed'],v['method']):v for v in rec}
    for tag,m in D.items():
        r=[by[x,s,m]for x in H for s in S];z=r[0]
        u=dict(tag=tag,kernel=tag[:2],method=m,primary=mean(100*x['wall']/x['n']for x in r),
                early=mean(100*x['early']/x['n']for x in r),wt=mean(x['wall']for x in r))
        u.update({k:mean(x[k]for x in r)for k in ('mode','addresses','capacity','split','bases_s','checks_s','quick_s','M','Q','B','bonus')})
        out.append(u)
    out.sort(key=lambda t:(t['primary'],t['early'],t['tag']))
    for group in ('00','10','20','23','33','43'):
        r=[x for x in out if x['kernel']==group]
        a=win[group]={}
        for d in (0,4,8):
            f=[v for v in r if d==0 or v['addresses']==d]
            best=f[0];a[str(d)]=best['method']
            print(group,d,best['tag'],round(best['wt'],3),round(best['primary'],5),round(best['quick_s']/1e6),'avg',round(mean(z['primary']for z in f),5))
    write(l+'-rank',out);Path('tables/aiddev-winners.json').write_text(json.dumps(win,indent=2)+'\n')
if __name__=='__main__':dev()
