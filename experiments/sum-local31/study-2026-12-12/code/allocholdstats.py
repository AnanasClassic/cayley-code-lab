from allocholdplan import arms
from allocstats import *
from allocprobestats import strata,groups
from pairpanel import analyze
def audit():
    L='allochold';p,H,M,S,rows=load(L);A=arms()
    assert len(rows)==len(set(A.values()))*1296 and len(H)==432 and len(S)==3 and set(M)==set(A.values())
    assert p['seconds']==2.
    T={};traces={};records=[]
    for v in rows:
        h,s,m=v['name'],v['seed'],v['method']
        q,traces[h,s,m]=proof(p,H,v,True)
        T[h,s,m]=q;records.append(q)
    scalar=0
    for m in M:
        if m[0]!='z':continue
        for h in H:
            for t in S:
                end1,r=traces[h,t,m];end2,w=traces[h,t,'w'+m[1:]]
                cap=min(end1,end2)
                assert [z for z in r if z[0]<=cap]==[z for z in w if z[0]<=cap]
                scalar+=1
    print('scalar paths',scalar,flush=True)
    assert scalar==5184
    write(L+'-runs',records)
    C=[('wall','opt',b)for b in A if b!='opt'and not '-'in b]+[(t,'opt','same-'+b)for b in ('original','uniform','sorted')for t in ('probes','checks')]
    assert len(C)==16
    extra=[('opt',b)for b in A if b.startswith('same-')]+[('scalar-opt','scalar-same-'+b)for b in ('original','sorted','cal')]
    analyze(L,H,S,T,A,C,extra,('wall','probes','checks','bases','s1','early'),strata=strata,groups=groups(H))
if __name__=='__main__':audit()
