"""Independent check of all three kinds of splits and compressed boundary labels."""
import sys,random,itertools,math,collections
import flatdistance as f,passcheck as pc
import clockcases
import cutsolve as t
import twoweight as tw
def brute(exe,N=14):
    rng=random.Random(878256210);cases=runs=0
    for n in range(1,17):
        for run in range(N):
            H=[list(f.ones(rng.randrange(1<<n)))for i in range(rng.randint(0,n+2))]
            k,d=pc.brute(n,H);cases+=1
            for m in t.MODES:
                r=t.solve(n,H,method=m,rank=rng.randint(1,8),rounds=rng.randint(1,8),order=rng.choice(('interleave','physical','first','last')),
                      power=8,maximum=n,exe=exe)
                assert r['k']==k and r['exact'] and d==r['weight']
                runs+=1
    print('all small binary kernels',cases,runs,flush=True)
def specific(exe,N=43):
    rng=random.Random(1873153);cases=trials=passes=0
    for i in range(N):
        p,B,s,L=(rng.choice((3,4,5)),rng.choice((9,13,16)),rng.choice((9,10,14)),rng.choice((0,3,6)))
        n,H,blocks,_=clockcases.make(695523971+i,p,B,s,L)
        results=[]
        for m in t.MODES:
            r=t.solve(n,H,method=m,provided=blocks,order=rng.choice(('interleave','physical','first','last')),
                power=8,maximum=16,exe=exe)
            assert r['exact'] and r['peak']<=(1<<8)*7//10
            results.append(r['weight'])
            passes+=r['passes'];trials+=1
        assert len(set(results))==1
        cases+=1
    print('forced small memory',cases,trials,passes,flush=True)
def full(exe):
    # For each possible layer use an injective check map. Plan must have zero
    # collisions on distinct words. Enumerate explicitly the sets at every state.
    rng=random.Random(8213579);cases=plans=covered=0
    for g in ((1,1,1,1,1,1,1,1),(3,2,4,1),(5,5),(2,3,5),(1,3,1,5,1),(4,5,3),(4,1,4,1,2),(6,3,1),(3,6,2)):
        n=sum(g);seq=[];b=0
        for size in g:seq.append(list(range(b,b+size)));b+=size
        groups=[v for v in seq if len(v)>1]
        H=[[i]for i in range(n)]
        rowspace=[0]*n
        C=[1<<i for i in range(n)]
        # Keep raw labels, then separately test compressed residuals on the same words.
        r,Q,_=t.label(n,H,rowspace,groups)
        for D in range(1,n+1):
            supports=[S for S in itertools.combinations(range(n),D)if all(sum(j in a for j in S)%2==0 for a in groups)]
            for m in t.MODES:
                support,report=t.binary(n,r,Q,seq,D,m,8,exe,0)
                assert not support and report['result']=='excluded' and report['targets']==len(supports)
                if m in t.MODES[:3]:
                    classes=collections.defaultdict(lambda:[set(),set()])
                    for S in supports:
                        for e in seq:
                            U=[j for j in e if j in S]
                            if not U:continue
                            c=1 if m=='bits'else min(2,len(U)) if m=='pairs'else len(U)
                            for i in range(0,len(U),c):
                                key=tuple(U[i:i+c])
                                prefix=tuple(x for x in S if x<=key[-1]);suffix=tuple(x for x in S if x>=key[0])
                                parity=int(m=='bits'and len(e)>1 and i%2)
                                a=classes[key,len(prefix)-c,parity]
                                a[0].add(prefix);a[1].add(suffix)
                    X=[0]*(D+1);Y=X.copy();X[0]=Y[0]=1
                    for (token,u,par),s in classes.items():
                        v=len(s[0]);w=len(s[1]);x=u+len(token)
                        if v>w or (v==w and x==D and u>0):Y[D-u]+=w
                        else:X[x]+=v
                    total=sum(v+w for v,w in zip(X,Y[::-1])if v*w)
                    assert total==report['volume'],(m,D,g,report,total)
                    covered+=sum(len(s[0])*len(s[1])for s in classes.values())
                    plans+=1
                cases+=1
    print('order tests',cases,'full library counts',plans,'state combinations',covered,flush=True)
def widthtest(exe):
    rng=random.Random(882271);tested=0
    for k in (3,7):
        for r in (3,63,64,65,112,129,255,257,513):
            n=k+r
            pats=[rng.getrandbits(k-1)<<1 for i in range(r)]
            for j in range(3):pats[j]|=1
            H=[list(f.ones(h)) + [k+i]for i,h in enumerate(pats)]
            d=min(x.bit_count()+sum((x&y).bit_count()%2 for y in pats)for x in range(1,1<<k))
            res=t.solve(n,H,maximum=6,provided=[],method='balance',exe=exe,power=20)
            assert res['exact'] and d==res['weight']
            tested+=1
    print('width tests',tested,flush=True)
if __name__=='__main__':
    exe=sys.argv[1]
    full(exe);widthtest(exe);brute(exe);specific(exe)
