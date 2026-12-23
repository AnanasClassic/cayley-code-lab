from allocstats import *
from allocprobeplan import arms
from pairpanel import analyze
from math import prod
from contextlib import redirect_stdout
from io import StringIO
def strata(h):
    x=h['params'];return f"{h['family']}/{x['size']}/{x['rate']}"
def groups(H):
    return {**{x:(lambda h,y=x:h['family']==y)for x in sorted({h['family']for h in H.values()})},
       **{'B'+str(x):(lambda h,y=x:h['params']['size']==y)for x in [240,300,360,420]},
       **{'R'+str(x):(lambda h,y=x:h['params']['rate']==y)for x in [35,50,65]}}
def test():
    L='allocprobe';a=arms();q=[1,4,16,64,256]
    # The common loader also prints missing by a wall clock of zero.
    # This study uses only work, so summarize the measured baseline separately.
    s=StringIO()
    with redirect_stdout(s):p,H,M,S,rows=load(L)
    assert p['seconds']==0. and p['rounds']==q[-1]and M==sorted(a.values())and len(H)==432 and len(S)==3
    assert len(rows)==len(a)*len(H)*len(S)
    print(s.getvalue().split(" missing")[0],"work limits only")
    d={};out=[]
    for r in rows:
        h=r['name'];c=r['counts'];T=c['record'];m=r['method'];Z=H[h];k=Z['k']
        assert c['bases']==q[-1] and c['checks']==k*q[-1] and not any(c[y]for y in ('inserts','queries','quick','count2','count4'))
        ins=[t for t in T if t[0]=='U'];assert len(ins)==len(r['events'])==c['count1']
        prev=0
        for z,(u,w,_)in zip(ins,r['events']):
            assert (float(z[1]),int(z[2]),int(z[3]))==(u,w,1) and int(z[5])>prev and (int(z[5])-1)//k==int(z[4])-1
            prev=int(z[5])
        assert 0<prev<=q[-1]*k
        C,info,leave,want=law(h)
        assert [(int(t[2]),int(t[3]))for t in T if t[1]=='quota']==list(C.items())
        tot,missed,overlap,marks=map(int,next(t[2:]for t in T if t[1]=='valid'))
        assert tot==q[-1] and 0<=missed<=tot and (tot-missed)*k<=overlap<=tot*k-missed and 0<=marks<=k*tot
        rec=dict(name=h,seed=r['seed'],method=m,family=Z['family'],n=Z['n'],k=k,valid=(tot-missed)/tot,deficit=k-overlap/tot,
                held=marks/tot,elapsed=r['wall'],bases_s=tot/r['wall'],**{'b'+str(b):min(int(u[2])for u in ins if int(u[4])<=b)for b in q})
        assert rec['b256']==r['events'][-1][1]
        d[h,r['seed'],m]=rec;out.append(rec)
    write(L+'-runs',out)
    v=prod(1-2.**(-j)for j in range(1,100))
    for k,m in a.items():
        R=[r for r in out if r['method']==m]
        print(k,'fraction valid, reference, mean deficit, checks/s',*[round(x,6)for x in(mean(r['valid']for r in R),v,mean(r['deficit']for r in R),mean(r['bases_s']*r['k']for r in R))])
    C=[("b256","opt",tag)for tag in a if tag!="opt"]
    analyze(L,H,S,d,a,C,[],['b'+str(b)for b in q],strata=strata,groups=groups(H),resources=('bases_s',))
if __name__=="__main__":test()
