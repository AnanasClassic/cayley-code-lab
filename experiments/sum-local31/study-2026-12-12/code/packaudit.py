"""Independent distance certificates for the ITEM_BOUND data.

Read the raw checks and use no search kernel, local detector or schedule.
The supplied local parity groups are first verified by direct Gaussian elimination.
"""
import csv,itertools,math,sys
from collections import Counter
import clockcases
def combine(Z):
    y=0
    for z in Z:y^=z
    return y
def prove(n,H,groups,S):
    assert S and len(S)==len(set(S))and 0<=min(S)<=max(S)<n
    assert all(not sum(i in row for i in S)%2 for row in H)
    A={};C=[0]*n
    for i,row in enumerate(H):
        x=combine(1<<j for j in row)
        for j in row:C[j]^=1<<i
        while x:
            t=x.bit_length()-1
            if t not in A:A[t]=x;break
            x^=A[t]
    left=set(range(n))
    D=len(S)-1
    a=D//2
    if D%2==0 and a%2:a-=1
    b=D-a
    # Schedules here are independent of any original search data.
    assert a>=0 and a//2+b//2==D//2
    sizes=[]
    for group in groups:
        x=combine(1<<j for j in group)
        while x:
            t=x.bit_length()-1
            if t not in A:raise ValueError('local equation outside row space')
            x^=A[t]
        assert len(group)==len(set(group))and left.issuperset(group)
        left.difference_update(group);sizes.append(len(group))
    # Enumerate syndrome values by a recursion over complete local masks.
    terms=[ [tuple(combine(z)for z in itertools.combinations([C[j]for j in g],d))
              for d in range(0,min(len(g),b)+1,2)] for g in groups]
    singles=[C[i]for i in sorted(left)]
    def local(q,w,x):
        if not w:yield x;return
        for i in range(q,len(terms)):
            for d in range(1,min(w//2,len(terms[i])-1)+1):
                if w==2*d:
                    for z in terms[i][d]:yield x^z
                else:
                    for z in terms[i][d]:yield from local(i+1,w-2*d,x^z)
    ways=[math.comb(len(left),d)for d in range(b+1)]
    for s in sizes:
        ways=[sum(math.comb(s,j)*ways[i-j]for j in range(0,min(i,s)+1,2))for i in range(b+1)]
    seen=set();count=0
    for w in range(b+1):
        m=0
        for j in range(w%2,min(w,len(left))+1,2):
            # For these certificates b<=5. Materialize singletons only at small weights.
            if w==j:
                stream=(combine(c)for c in itertools.combinations(singles,j))
            else:
                free=[combine(c)for c in itertools.combinations(singles,j)]
                stream=(z^u for z in local(0,w-j,0)for u in free)
            for x in stream:
                if x in seen:raise ArithmeticError('Nonzero smaller word exists')
                if w<=a:seen.add(x)
                m+=1
        assert ways[w]==m
        count+=m
    assert len(seen)==sum(ways[:a+1])
    return count,len(seen)
def run(table='tables/pack-ref.csv'):
    R=list(csv.DictReader(open(table)));output=Counter();total=peak=0
    for i,v in enumerate(R):
        s,p,B,q,L=map(int,(v[x]for x in ('seed','p','B','s','L')))
        n,H,groups,T=clockcases.make(s,p,B,q,L)
        d=int(v['weight'])
        assert d==int(v['lower'])
        for a in ('shared','radius'):
            A=[int(x)-1 for x in v[a+'_support'].split()]
            assert d==len(A)==len(set(A))==int(v[a+'_lower'])==int(v[a+'_weight'])
            assert 0<=min(A)<=max(A)<n
            assert not any(sum(x in r for x in A)%2 for r in H)
        w,h=prove(n,H,groups,A)
        total+=w;peak=max(peak,h);output[d]+=1
        if (i+1)%36==0:print('proved',i+1,total,peak,flush=True)
    print('independent certificates',len(R),total,peak,sorted(output.items()))
if __name__=='__main__':run(*sys.argv[1:])
