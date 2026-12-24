"""Tiny exact audits for the projection proofs, without floating-point entropy."""
import math,itertools,collections,random,sys
def reduce(A):
    rows={}
    for x in A:
        for i in sorted(rows,reverse=True):
            if (x>>i)&1:x^=rows[i]
        if x:
            t=x.bit_length()-1
            for i,z in rows.items():
                if z>>t &1:rows[i]=z^x
            rows[t]=x
    return tuple(rows[i] for i in sorted(rows))
def spaces(B):
    S={()}
    for x in range(1,1<<B):
        S|={reduce((*a,x))for a in S}
    return sorted(S,key=lambda a:(len(a),a))
def dot(A,x):return sum(((x&z).bit_count()%2)<<j for j,z in enumerate(A))
def power(cnt):
    return math.prod(v**v for v in cnt.values())
def local(V,A):
    pos=0;maps=[]
    for kind,p in V:
        m=tuple((a>>pos)&((1<<p)-1)for a in A if pos<a.bit_length()<=pos+p)
        assert len(reduce(m))==len(m)
        maps.append((kind,pos,(1<<p)-1,reduce(m)));pos+=p
    assert sum(len(m[-1])for m in maps)==len(A)
    return maps
def typekey(V,x):
    pos=0;key=[]
    for kind,p in V:
        key.append((kind,(x>>pos)&((1<<p)-1)));pos+=p
    return tuple(sorted(key))
def audit(V,A,selection=None):
    B=sum(k for _,k in V);blocks=local(V,A)
    by=collections.defaultdict(dict)
    for x in range(1<<B):by[typekey(V,x)].setdefault(dot(A,x),[]).append(x)
    checks=sharp=0
    for z in by.values():
        outputs=list(z);n=len(outputs)
        # Intersecting with outputs outside the type can only weaken the bound.
        masks=range(1,1<<n) if selection is None else set([1,(1<<n)-1]+[selection.randrange(1,1<<n)for _ in range(6)])
        for mask in masks:
            Y=[x for j,y in enumerate(outputs)if mask>>j & 1 for x in z[y]]
            M=len(Y);q=mask.bit_count()
            ax=collections.Counter();am=collections.Counter();az=collections.Counter()
            for x in Y:
                for kind,pos,m,L in blocks:
                    b=(x>>pos)&m
                    am[kind,L]+=1;ax[kind,L,b]+=1;az[kind,L,dot(L,b)]+=1
            # Raise both bounds to |Y|, turning them into integer comparisons.
            lhs=(M**M)*power(ax)
            rhs=min(power(am),power(az)*(q**M))
            assert lhs<=rhs,(V,A,Y)
            checks+=1;sharp+=lhs==rhs
    return checks,sharp

def matrices():
    cases=[[(0,1)]*4,[(0,1),(1,1)]*2,[(0,2)]*2,[(0,1),(1,2),(0,1)]]
    S=spaces(4)
    assert len(S)==67
    N=M=0
    for V in cases:
        for A in S:
            n,m=audit(V,A);N+=n;M+=m
    print('All four-bit maps, type intersections and output subsets',len(S)*len(cases),N,'equalities',M)
    rng=random.Random(582318111);T=Z=0
    for _ in range(90):
        V=rng.choice([[(0,1)]*6,[(0,2)]*3,[(0,1),(1,2)]*2,[(0,3)]*2])
        A=reduce(rng.sample(range(1,64),rng.randrange(7)))
        n,m=audit(V,A,rng);T+=n;Z+=m
    print('Sampled six-bit maps',T,'type tests, equalities',Z)
def subsets(n,k):return [sum(1<<i for i in s)for s in itertools.combinations(range(n),k)]
def chunks():
    count=pairs=0
    for n in range(1,10):
        for d in range(n+1):
            X=subsets(n,d)
            for m in range(n+1):
                sets=subsets(n,m)
                for z in range(max(0,d+m-n),min(d,m)+1):
                    R=[{x for x in X if (x&A).bit_count()==z}for A in sets]
                    expected=math.comb(m,z)*math.comb(n-m,d-z)
                    assert all(len(r)==expected for r in R)
                    actual=set(X);steps=0
                    while actual:
                        part=max((actual&r for r in R),key=len)
                        assert len(part)*len(X)>=expected*len(actual)
                        actual-=part;steps+=1
                    assert steps<=math.ceil(len(X)*(1+math.log(len(X)))/expected)
                    count+=1;pairs+=len(sets)*len(X)
    print('Greedy chunk covers',count,'explicit incidence pairs',pairs)
def batches():
    # Match sums of separate output parts and reconstruct all lifts by
    # elimination. Check every nonempty pair of two-bit output lists.
    S=spaces(4);checks=0
    for H in S:
        C=[x for x in range(16)if not dot(H,x)]
        for T in (reduce((1,2,4,8)),reduce((3,5,9,15)),reduce((3,5,6)),()):
            lifted=collections.defaultdict(list)
            for x in C:lifted[dot(T,x)].append(x)
            codewords=list(lifted)
            J=reduce(h for h in range(16)if all((h&y).bit_count()%2==0 for y in codewords))
            assert {y for y in range(16)if not dot(J,y)}==set(codewords)
            section={}
            for y in codewords:
                x=next(x for x in C if dot(T,x)==y)
                section[y]=x
            for a,b in itertools.product(range(1,16),repeat=2):
                U=[y for y in range(4)if a>>y&1]
                V=[y<<2 for y in range(4)if b>>y&1]
                actual=sorted(x for x in C if x and (dot(T,x)&3)in U and (dot(T,x)&12)in V)
                got=[]
                for i in range(0,len(U),2):
                    A=collections.defaultdict(list)
                    for w in U[i:i+2]:A[dot(J,w)].append(w)
                    for j in range(0,len(V),2):
                        for w in V[j:j+2]:
                            for u in A.get(dot(J,w),()):
                                y=u^w
                                for h in lifted[0]:
                                    x=section[y]^h
                                    if x:got.append(x)
                assert actual==sorted(got),(H,T,a,b)
                checks+=1
    print('Exhaustive two-by-two batch comparisons',checks)
if __name__=='__main__':matrices();chunks();batches()
