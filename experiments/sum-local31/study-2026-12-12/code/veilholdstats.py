from veilholdplan import arms
from veilrun import origin
from veilstats import unpack,load,write,Path,mean,Counter,canonical,digest
from veilcases import SHAPES,GROUPS
from pairpanel import analyze
from math import comb
from foldstats import extract
L="veilhold"
WORK=("top","unbiased","aligned","unaligned","showntop")
def audit():
    p,H,M,S,rows=load(L);A=arms()
    assert p["seconds"]==2.4 and p["rounds"]==1024 and set(A.values())==set(M)and len(S)==3 and len(H)==300 and len(rows)==len(M)*900
    assert Counter((v['family'],*(v['params'][q]for q in ('J','L','z','pct')))for v in H.values())==Counter((g,*q,a)for g in GROUPS for q in SHAPES for a in (0,3,8))
    for h,v in H.items():
        b=Path('shown',h+'.txt').read_bytes()
        assert digest(b)==v['params']['shown']and canonical(b)==(v['n'],v['r'],v['rref_sha256'])
        v.update(J=v["params"]["J"],L=v["params"]["L"])
    totals=[];T={};count=0;paired=0
    for v in rows:
        h,s,m=v["name"],v["seed"],v["method"]
        assert origin(m)==v["counts"]["source"]
        z=unpack(p,H,v)
        if origin(m)=='shown':assert z['via']==5
        if z['strategy'].startswith('top-'):
            x,hist=extract(p,H,{**v,"method":z['strategy']})
            k=H[h]["k"];l=min(256,k//2)
            f=next(a for a in v["counts"]["record"] if a[:2]==['F','fallback'])
            a,b,c=next(a for a in v['counts']['record']if a[:2]==['F','fixed'])[6:9]
            assert int(a)==1024*comb(l,2)and int(b)==1024*comb(k-l,2)
            assert int(c)==8*int(b)==x['compare'] and x['full']==comb(k+1,2)+int(b)
            assert x["proposals"]==1024*256
            z.update(fixed=x['fixed'],time=x['fixed_time'],signed=int(f[-1]),proposals=x['proposals'],compare=x['compare'],
                     full=x['full'],inserts=int(a),queries=int(b),accepted=x["passed"])
            count+=1
        T[h,s,m]=z;totals.append(z)
    eligible={}
    for h in H:
        active=0
        for s in S:
            f=lambda a:T[h,s,A[a]]
            for a in ('top','aligned','unbiased','unaligned','hidden','neutral','corr','noimpulse','guide','noleaves'):
                assert all(f(a).get(k)==f("top").get(k)for k in('passes','found','lr','covered','degree','via'))
            if f("top")['via']in (3,4):
                active+=1
                for a in WORK:
                    assert all(f("top")[k]==f(a)[k]for k in ('proposals','compare','full','inserts','queries','signed'))
                assert f('top')['accepted']==f('aligned')['accepted']
                assert f('unbiased')['accepted']==f('unaligned')['accepted']
                paired+=1
        if active==3:eligible[h]=H[h]
    assert len(eligible)>0
    print("work observations",count,"matched blocks",paired,"three-seed matrices",len(eligible))
    print("via",Counter((T[h,s,A['guide']]['via'],x["params"]["pct"])for h,x in H.items()for s in S))
    write(L+'-runs',totals)
    return H,S,T,eligible
def report(H,S,T,eligible):
    A=arms()
    C=[('wall','guide',z)for z in ('direct','older','omit','previous')]+[('wall','hidden','neutral')]
    E=[('guide',z)for z in ('priorplus','allrows','short','hidden','noimpulse','noleaves','soft','strict','deep','shallow','shown')]+[('hidden',z)for z in ('direct','corr','shownwalk')]+[('shown','direct'),('showntop','top')]
    req=[('all',*z)for z in C]+[('extra','wall','guide','omit'),('extra','wall','hidden','neutral')]
    groups={'extra':lambda v:v['params']['pct']!=0,'J3':lambda v:v['J']==3,'J45':lambda v:v['J']in(4,5),'J67':lambda v:v['J']>5}
    groups.update({str(q):lambda v,q=q:v['params']['pct']==q for q in (0,3,8)})
    strata=lambda v:v['family']+str(v['params']['pct'])
    R=analyze(L+'-timed',H,S,T,A,C,E,('wall','early'),primary_groups=('all','extra'),groups=groups,strata=strata,requests=req,resources=())
    a={t:A[t]for t in WORK}
    G={g:b for g,b in groups.items()if any(b(v)for v in eligible.values())}
    W=analyze(L+'-work',eligible,S,T,a,[('fixed','top','unbiased'),('fixed','aligned','unaligned')],
      [('top','aligned'),('top','unaligned'),('unbiased','unaligned'),('top','showntop')],('fixed',),groups=G,strata=strata,resources=('time',))
    result=R+W;assert len(result)==9
    mx=0
    for j,r in enumerate(sorted(result,key=lambda t:t['p_sign'])):
        mx=max(mx,min(1.,(len(result)-j)*r['p_sign']));r['p_holm']=mx
    for r in result:print('confirm',r['group'],r['H'],r['metric'],r['first'],r['other'],*[round(r[k],6)for k in('delta_pp','mean_w','other_w','wins','ties','losses','p_holm')])
    write(L+'-primary',result)
if __name__=="__main__":report(*audit())
