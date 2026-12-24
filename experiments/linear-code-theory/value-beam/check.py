"""Small exact checks for the anchored value and lookahead. Python 3.10+."""
from itertools import product, combinations
from collections import deque,Counter
from random import Random
from math import comb

def members(z):
    while z:
        a=z&-z
        yield a.bit_length()-1
        z^=a

def syn(A,x):
    s=0
    for i in members(x):s^=A[i]
    return s

def look(A,J,s,t):
    # All choices of at most t distinct indices.
    best=(s.bit_count(),0)
    for h in range(1,min(t,J.bit_count())+1):
        for S in combinations(members(J),h):
            x=sum(1<<j for j in S)
            best=min(best,(h+(s^syn(A,x)).bit_count(),x))
    return best

def distances(A,r,J):
    # Includes the r unit generators. Exact values.
    edges=[1<<i for i in range(r)]+[A[i] for i in members(J)]
    d=[-1]*(1<<r);d[0]=0
    q=deque([0])
    while q:
        s=q.popleft()
        for v in edges:
            if d[s^v]<0:
                d[s^v]=d[s]+1;q.append(s^v)
    return d

def test():
    r=k=3;I=(1<<k)-1
    counts=Counter()
    for A in product(range(1<<r),repeat=k):
        table=[distances(A,r,J) for J in range(1<<k)]
        w=[x.bit_count()+syn(A,x).bit_count() for x in range(1<<k)]
        D=min(w[1:])
        assert D==min(1+table[I^(1<<i)][A[i]] for i in range(k))
        counts['matrices']+=1
        for J in range(1<<k):
            for s in range(1<<r):
                value=table[J][s]
                assert value==look(A,J,s,k)[0]
                assert value==min([s.bit_count()]+[1+table[J^(1<<i)][s^A[i]] for i in members(J)])
                assert value==min([s.bit_count()]+[1+table[J][s^A[i]] for i in members(J)])
                v=s.bit_count()
                for t in range(3):
                    assert v==look(A,J,s,t)[0]
                    exact=min(v,t+1)
                    assert exact<=value<=v
                    v=min([s.bit_count()]+[1+look(A,J,s^A[i],t)[0] for i in members(J)])
                    counts['truncated']+=1
                counts['states']+=1
        for P in range(1,1<<k):
            s=syn(A,P);m=P.bit_count()
            if 2*m<=D: assert table[I][s]==m
            good=any(w[x]==D and (x&P)==P for x in range(1,1<<k))
            for a in members(P):
                J=I^(1<<a)
                assert (m+table[J][s]==D)==good
                assert (m+table[I^P][s]==D)==good
                if good: assert table[I][s]==min(m,D-m)
                if good and m<D and w[P]>D:
                    for i in members(I^P):
                        if m+1+table[J][s^A[i]]==D:
                            assert any(w[x]==D and (x&(P|(1<<i)))==(P|(1<<i)) for x in range(1,1<<k))
                counts['prefix']+=1
    print(counts)
    # A monotone one-step greedy counterexample; same state with different masks.
    s=0b11110000;A=[0b11001111,0b00111111]
    assert [look(A,3,s,j)[0] for j in range(3)]==[4,4,2]
    print('mentor example',[look(A,3,s,j)[0] for j in range(3)])
    # Free columns with a common syndrome, fixed forbidden anchor, different masks.
    A=[7,3,6,5];J=14
    choices={}
    for P in range(1,16,2):
        s=syn(A,P);u=look(A,15^P,s,4)[0]
        if s in choices and choices[s][1]!=u:
            print('mask example',A,'syndrome',s,choices[s],(P,u))
            break
        choices[s]=(P,u)
    else:
        raise AssertionError('missing mask example')
if __name__=='__main__':test()
