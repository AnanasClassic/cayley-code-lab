"""Finite tests of the combinatorial deletion argument. Small random matrices."""
from check import *
def log_layers(A,a,B,t,omit=0):
    full=((1<<len(A))-1)^omit
    front={1<<a}
    exposed=1<<a
    log=[]
    for layer in range(2,full.bit_count()+1):
        pool={p|(1<<i) for p in front for i in members(full^p)}
        tested=set();ranked=[]
        for p in pool:
            s=syn(A,p)
            for h in range(min(t,(full^p).bit_count())+1):
                for S in combinations(members(full^p),h):
                    tested.add(p|sum(1<<j for j in S))
            v,y=look(A,full^p,s,t)
            ranked.append((v,p,y))
        win=tuple(sorted(ranked)[:B])
        old=exposed
        for v,p,y in win:exposed|=p|y
        log.append((front,old,win,tested,exposed))
        front={p for v,p,y in win}
    return log
def test():
    rng=Random(170121);counts=Counter()
    for trial in range(80):
        k=7;a=rng.randrange(k);A=[rng.getrandbits(k) for _ in range(k)]
        for t in (0,1,2):
            for B in (1,2,4):
                counts['runs']+=1
                C=B*(t+1)
                L=log_layers(A,a,B,t)
                for j in members(((1<<k)-1)^(1<<a)):
                    missing=log_layers(A,a,B,t,1<<j)
                    for i,(front,K,win,seen,K2) in enumerate(L):
                        if K2>>j&1:break
                        assert missing[i][2]==win
                        counts['same_winners']+=1
                for m,(_,_,_,tested,_) in enumerate(L):
                    for u in tested:
                        for i,(front,K,win,seen,K2) in enumerate(L[:m+1]):
                            if (u&~K2)==0 or u in seen:break
                        P=next(p for p in front if (u&p)==p)
                        assert P.bit_count()==1+i and (P&~K)==0
                        assert K.bit_count()<=1+C*i
                        assert 1<=(u&~K).bit_count()<=C
                        if i<m: counts['covered_before_test']+=1
                        counts['witness']+=1
    print(counts)
if __name__=='__main__':test()
