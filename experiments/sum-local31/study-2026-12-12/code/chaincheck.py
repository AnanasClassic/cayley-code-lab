"""Independent enumeration of adjacency by supports. No reliance on token planning in C++."""
from collections import defaultdict, Counter
import itertools,sys,math,random
import chainprice,cutcheck,chainsolve as t
def check(exe,N=24):
    counts=panels=0; improvements=0;batches=0
    rng=random.Random(938820048)
    for it in range(N):
        if it%5==0:g=[1]*17
        else:
            g=[];n=rng.randint(10,19)
            while n:
                k=rng.choice([1,1,rng.randint(1,min(6,n))])
                g.append(k);n-=k
        n=sum(g);seq=[];b=0
        for size in g:seq.append(list(range(b,b+size)));b+=size
        groups=[v for v in seq if len(v)>1]
        H=[[i]for i in range(n)]
        r,Q,_=t.label(n,H,[0]*n,groups)
        for D in rng.sample(list(range(1,n+1)),3):
            supports=[S for S in itertools.combinations(range(n),D)if all(sum(j in a for j in S)%2==0 for a in groups)]
            for m in t.SHAPES[:3]:
                classes=defaultdict(lambda:[set(),set()])
                desc={}
                for S in supports:
                    path=[]
                    for e in seq:
                        U=[j for j in e if j in S]
                        if not U:continue
                        c=1 if m=='bits'else min(2,len(U)) if m=='pairs'else len(U)
                        for i in range(0,len(U),c):
                            tok=tuple(U[i:i+c])
                            prefix=tuple(x for x in S if x<=tok[-1]);suffix=tuple(x for x in S if x>=tok[0])
                            parity=int(m=='bits'and len(e)>1 and i%2)
                            k=(tok,len(prefix)-c,parity)
                            a=classes[k];a[0].add(prefix);a[1].add(suffix)
                            path.append(k)
                    desc[S]=path
                flags={}
                for k,s in classes.items():
                    tok,u,par=k
                    v=len(s[0]);w=len(s[1])
                    flags[k]=v>w or (v==w and u+len(tok)==D and u>0)
                edges=defaultdict(lambda:defaultdict(set))
                for S,path in desc.items():
                    cut=[flags[k]for k in path];assert cut==sorted(cut)
                    split=sum(len(k[0])for k in path if not flags[k])
                    A=S[:split];B=S[split:]
                    groupsplit=[i for i,G in enumerate(groups,1)if sum(j in A for j in G)%2]
                    assert len(groupsplit)<=1
                    edges[split,tuple(groupsplit)][A].add(B)
                exact=sorted0=total=0
                C=(1<<8)*7//10-1
                for item,neighbors in edges.items():
                    sets=sorted(neighbors.values(),key=len,reverse=True)
                    assert all(v>=w for v,w in zip(sets,sets[1:]))
                    total+=len(sets)+len(sets[0])
                    a=[(1,len(q)) for q in sets]
                    v,i,j,b,w=chainprice.design(a,C)
                    exact+=v;sorted0+=w
                counts+=len(supports)
                costs=[]
                for s in ['','sorted-','peel-']:
                    sup,q=t.binary(n,r,Q,seq,D,s+m,8,exe,0)
                    assert not sup and q['queries']==q['planned']and q['targets']==len(supports)
                    if s:
                        assert total==q['volume'],(it,g,D,m,s,total,q)
                        assert q['planned']==(sorted0 if s=='sorted-'else exact),(it,g,D,m,s,exact,sorted0,q)
                    costs.append(q['queries']);batches+=q['passes']
                assert costs[0]>=costs[1]>=costs[2],costs
                improvements+=costs[0]>costs[2]
                panels+=1
                del edges
    print('Direct matching',N,'ordered products',panels,'designs',counts,'supports',improvements,'strict gains',batches,'total batches',flush=True)
def main(exe):
    check(exe)
    cutcheck.t=t
    cutcheck.full(exe)
    cutcheck.widthtest(exe)
    cutcheck.brute(exe,N=10)
    cutcheck.specific(exe)
if __name__=='__main__':main(*sys.argv[1:])
