from rebuildholdplan import arms
from rebuildstats import extra,load,write,Counter,mean
from rebuildcases import CONFIGS,MIXES,GROUPS
from pairpanel import analyze
from prepare import canonical,digest
from pathlib import Path
label='rebuildhold'
def audit():
    p,H,M,S,rows=load(label);A=arms()
    assert p["seconds"]==2.8 and set(A.values())==set(M)and len(S)==3 and len(H)==360 and len(rows)==len(M)*1080
    assert Counter((v['family'],*(v['params'][q]for q in ('J','L','z','cut','pct')))for v in H.values())==Counter((g,*q,*a)for g in GROUPS for q in CONFIGS for a in MIXES)
    for h,v in H.items():
        b=Path('shown',h+'.txt').read_bytes()
        assert digest(b)==v['params']['shown']and canonical(b)==(v['n'],v['r'],v['rref_sha256'])
        v.update(J=v["params"]["J"],L=v["params"]["L"])
    totals=[];T={};count=0
    for v in rows:
        h,s,m=v["name"],v["seed"],v["method"]
        z=extra(p,H,v)
        z.update(config=H[h]["params"]["shape"],variant=H[h]["params"]["mix"])
        T[h,s,m]=z;totals.append(z)
    write(label+'-runs',totals)
    return H,S,T
def report(H,S,T):
    A=arms()
    C=[('wall','primary',z)for z in ('g2','g4','prior','whole','direct')]+[('wall','bias','zero')]
    R=[('all',*z)for z in C]+[('high',*z)for z in C[:2]]+[('extra','wall','primary','whole')]
    O=[('primary',z)for z in A if z!='primary'and ('wall','primary',z)not in C]+[('g4','g2'),('earlier','basic')]
    groups={'extra':lambda v:v['params']['pct']!=0,'low':lambda v:v['J']<=5,'high':lambda v:v['J']>=6,
            'out':lambda v:v['J']==8 or v['L']==13,'added':lambda v:v['params']['mix']==3}
    groups.update({str(q):lambda v,q=q:v['params']['pct']==q for q in (0,5,12,9)})
    groups.update({'J'+str(q):lambda v,q=q:v['J']==q for q in range(3,9)})
    strata=lambda v:v['family']+str(v['params']['mix'])+('H'if v['J']>=6 else 'L')
    analyze(label,H,S,T,A,C,O,('wall','early'),primary_groups=('all','extra','high'),groups=groups,strata=strata,requests=R,resources=())
    costs=[]
    for group,f in {'all':lambda x:True,**groups}.items():
        for tag,m in A.items():
            r=[T[h,s,m]for h in H if f(H[h])for s in S]
            costs.append(dict(group=group,tag=tag,N=len(r),active=sum(x['via']in(3,4)for x in r),partial=sum(x['via']==4 for x in r),
                        complete=sum(x['via']==3 for x in r),wall=mean(x['wall']for x in r),rate=mean(x['rate']for x in r),
                        share=mean(x.get('lr',0)/x['r']for x in r),
                        **{t:mean(x.get(t,0)for x in r)for t in ('setup','passes','unif','done','extra_pass','found','degree','bases')}))
    write(label+'-budget',costs)
if __name__=="__main__":report(*audit())
