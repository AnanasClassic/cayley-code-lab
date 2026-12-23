from tangentstats import audit as extract
from foldstats import IMP,traits,extract as ordinary,weight,write,load
from starholdplan import arms
from starcases import GROUPS,SHAPES
from pairpanel import analyze
from math import comb
from collections import Counter
import json
L='starhold'
def scan():
    p,H,M,S,rows=load(L);A=arms()
    assert p['rounds']==1024 and p['seconds']==3 and len(H)==300 and len(S)==3 and len(rows)==len(set(A.values()))*900 and set(A.values())==set(M)
    assert Counter((v['family'],v['J'],v['L'],v['z'])for v in H.values())=={(g,*t):3 for t in SHAPES for g in GROUPS}
    prior={x['rref_sha256']for f in ('polhold','foldhold','levelwork','energetic')for x in json.load(open(f+'.json'))}
    assert all(v['rref_sha256']not in prior for v in H.values())
    chains={};init={};R={};history={};groups={};rec=[]
    for v in rows:
        h,s,m=v['name'],v['seed'],v['method']
        q,x=ordinary(p,H,v)if m==IMP else extract(H,p,v)
        v0=v['counts'];T=v0['record']
        k=H[h]['k'];S0=comb(k+1,2)
        q['s01']=weight(v,.1)
        if m!=IMP:
            b,z=x
            mode,g,G,o,pad,tau,u,f,count,cycle,scale=traits(m)
            fixed=(q['proposals'],q['legal'],q['passed'])
            key=(h,s,g,count,cycle,scale)
            assert chains.setdefault(key,fixed)==fixed
            start=[v[1:]for v in z if v[0]==0]
            assert start and init.setdefault((h,s),start)==start
            def take(label):return list(map(int,next(t[2:]for t in T if t[:2]==['F',label])))
            top,falls,floor,signature=take('top')
            assert top==(mode=='top')and 0<=floor<=q['checks']
            if top:
                assert q['checks']==S0+v0['queries']
                fixedfall,sig=take('fallback')
                q.update(fallback=fixedfall,index_hash=sig)
                assert groups.setdefault((h,s),sig)==sig and fixedfall<=falls
                assert q['full']==S0+1024*comb(k-min(256,k//2),2)
                assert q['compare']==8*(q['full']-S0)
            else:assert not falls
            if G==8 and tau==18 and mode=='hit':
                assert floor==1000000+S0
                q['million']=min(w for b0,c,w,idx in z if c<=floor)
            else:assert not floor
            q['extra']=q['full']-S0
            history[h,s,m]=x
        rec.append(q);R[h,s,m]=q
    repeats=triples=0
    for h in H:
        for s in S:
            f=lambda c:R[h,s,A[c]]
            for a in ('off','log','corr','plane','full','zero','tangent'):
                u,v=f('top-star'),f('top-'+a)
                assert [u[g]for g in ('proposals','compare','full','index_hash')]==[v[g]for g in ('proposals','compare','full','index_hash')]
                assert u['proposals']==256*1024
                triples+=1
            for a in ('star','off','winner'):
                i,u=history[h,s,A[a]];j,v=history[h,s,A['scalar-'+a]]
                b=min(i,j)
                assert [r for r in u if r[0]<=b]==[r for r in v if r[0]<=b]
                repeats+=1
    assert len(groups)==len(init)==900 and repeats==2700
    print('initializations',len(init),'matched chains',len(chains),'full-check comparisons',triples,'scalar replay',repeats,'max return',max(v['elapsed']for v in rec))
    write(L+'-runs',rec)
    return H,S,R
def report(H,S,R):
    A=arms()
    C=[('fixed','top-star','top-'+t)for t in ('off','plane','corr')]+[('million','star','off')]+[('wall','star',t)for t in ('zero','off','log','corr','plane','winner')]+[('wall','equal','cheap')]
    E=[('star',b)for b in ('quarter','full','tangent','previous','untied','direct','imp','equal','linear')]+[('top-star','top-'+b)for b in ('log','zero','full','tangent','winner')]+[('scalar-star','scalar-'+b)for b in ('off','winner')]+[('winner','off'),('equal','linear')]
    def use(tag,metric):
        m=A[tag]
        if metric in ('wall','early','s01'):return True
        if m==IMP:return False
        mode,g,G,o,pad,tau,*_=traits(m)
        if metric=='million':return G==8 and tau==18 and mode=='hit'
        return True
    group={'J'+q:(lambda z,q=q:str(z['J'])in q) for q in ('3','4','5','45','67','4567')}
    strata=lambda z:f"{z['family']}-{z['J']}-{z['L']}-{z['z']}"
    analyze(L,H,S,R,A,C,E,('fixed','million','wall','early','s01'),groups=group,strata=strata,eligible=use,resources=('bases_s','checks_s','fixed_time'))
if __name__=='__main__':report(*scan())
