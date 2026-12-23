from pointholdplan import arms
from pointstats import *
from pointprobestats import strata,groups
from pairpanel import analyze
def audit():
    L='pointhold';p,H,M,S,rows=load(L);A=arms()
    assert len(rows)==len(set(A.values()))*1152 and len(H)==384 and len(S)==3 and set(M)==set(A.values())
    assert p['seconds']==2.4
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
    assert scalar==4608
    write(L+'-runs',records)
    C=[('wall','greedy',b)for b in ('basic','bit','ordinary','same','individual','wander','limit','middle','best-finite','joins','loose')]
    C+=[(t,'greedy','match-'+b)for b in ('same','individual')for t in ('probes','checks')]
    B=[('all',*q)for q in C]+[('distinct','wall','greedy',t)for t in ('ordinary','same','joins')]
    assert len(C)==15 and len(B)==18
    extra=[('greedy',b)for b in A if b!='greedy']+[('scalar-greedy','scalar-match-'+b)for b in ('ordinary','same','individual')]
    def use(tag,metric):
        return not(A[tag].startswith('c-')and metric in ('checks','bases','probes'))
    G=groups(H);assert sum(G['distinct'](x)for x in H.values())==216
    analyze(L,H,S,T,A,C,extra,('wall','probes','checks','bases','s1','early','s01'),strata=strata,groups=G,eligible=use,requests=B,primary_groups=('all','distinct'))
if __name__=='__main__':audit()
