"""Independent finite prefix check. Does not fit data or approximate the rate function.
Zero target entries are counted before applying the random outer projection. This is
a check of the exponential scale only. A successful information set must meet a
nonzero target at least once.
"""
import math,csv,itertools
from fractions import Fraction
from math import comb,factorial,log2
def triple_counts(B,U):
    # G(X,Y)=(1+3XY+3X^2Y^2+X^3Y^2)^(B-U)(1+XY)^U.
    # Return counts indexed by number of positions before first target.
    # f is number of completely seen inactive triples. Additional ranks have
    # generating function F=(1+3z+3z^2)^a (1+z)^U.
    # (1+4z+6z^2+3z^3) F' = [(3a+U)+(9a+3U)z+(6a+3U)z^2] F.
    C=B-U
    for f in range(C+1):
        a=C-f
        D=[comb(C,f)]
        for j in range(2*a+U):
            v=(3*a+U-4*j)*D[j]
            if j>=1:v+=(9*a+3*U-6*(j-1))*D[j-1]
            if j>=2:v+=(6*a+3*U-3*(j-2))*D[j-2]
            assert v%(j+1)==0 and v>0
            D.append(v//(j+1))
        assert sum(D)==comb(C,f)*(7**a)*(1<<U)
        yield f,D
def triple(B,U,K):
    n=B*3;T=2*U
    counts=[0]*(n-T+1);valid=0
    for f,D in triple_counts(B,U):
        for r,v in enumerate(D):
            if r+2*f>=K:counts[r+3*f]+=v
        valid+=sum(D)
    assert valid==(1<<(n-T))
    # For any given subset of j safe positions, arbitrary order within it,
    # then one of T first hits, then arbitrary order on remaining positions.
    W=0;m=factorial(n-1)
    for j,c in enumerate(counts):
        W+=c*T*m
        if j+1<len(counts):m=m*(j+1)//(n-1-j)
    return Fraction(W,factorial(n))
def triple_single(B,U,K):
    # Distinguish the unique touched active triple. Its possible sizes
    # 1,2,3 give respectively 2,2,2/3 weighted choices for exactly one
    # selected one. The final arrival must increase the local rank.
    n=3*B
    r=Fraction()
    for f,D in triple_counts(B-1,U-1):
        for l,w in [(1,2),(2,2),(3,Fraction(2,3))]:
            t=K-2*f-min(2,l)
            if not 0<=t<len(D):continue
            j=3*f+t+l
            last=j-3*(f+(l==3))
            r+=U*w*Fraction(D[t]*last,j*comb(n,j))
    return r
def pair_single(N,u,v,k,m=2,exact=False):
    # Separate states 0 first-target positions, one light or one heavy.
    C=N//2
    b=[[Fraction(i==0)if exact else float(i==0)]for i in range(3)]
    score=0.
    for j in range(k):
        a=[[(Fraction(0) if exact else 0.)]*(j+2)for _ in b]
        for g,ar in enumerate(b):
            for t,x in enumerate(ar):
                if not x:continue
                l=C-j+t;h=C-t
                z=x/(l+m*h)
                a[g][t]+=z*(l-u+(g==1))
                a[g][t+1]+=z*(m*(h-v+(g==2)))
                if not g:
                    a[1][t]+=z*u
                    a[2][t+1]+=z*(m*v)
        if not exact:
            y=sum(map(sum,a));score-=log2(y);a=[[x/y for x in ar]for ar in a]
        b=a
    if exact:return sum(b[0]),sum(b[1])+sum(b[2])
    return score-log2(sum(b[0])),score-log2(sum(b[1])+sum(b[2]))
def brute_single(n,ones,group,cap,k):
    total=0;good=0
    for seq in itertools.permutations(range(n)):
        total+=1;selected=[];count={}
        for x in seq:
            g=group(x)
            if count.get(g,0)<cap:
                count[g]=count.get(g,0)+1;selected.append(x)
                if len(selected)==k:break
        if sum(v in ones for v in selected)==1:good+=1
    return Fraction(good,total)
def expanded(N,u,v,k,m=2,exact=False):
    """Two rates 1,m. Each step retains only still unhit paths.
    For larger inputs rescale at every step to avoid underflow.
    """
    assert N%2==0
    C=N//2;b=[Fraction(1)]if exact else [1.]
    score=0.
    for j in range(k):
        a=[Fraction(0) if exact else 0.]*(len(b)+1)
        for t,x in enumerate(b):
            if x:
                l=C-j+t-u;h=C-t-v
                assert l>=0 and h>=0
                z=x/(l+u+m*(h+v))
                if l:a[t]+=z*l
                if h:a[t+1]+=z*(m*h)
        if not exact:
            y=sum(a);score-=log2(y);a=[x/y for x in a]
        b=a
    return sum(b)if exact else score
def brute(n,ones,need,k):
    total=0;good=0
    for x in itertools.permutations(range(n)):
        total+=1
        z=[]
        for i in x:
            if i in ones:break
            z.append(i)
        if need(z)>=k:good+=1
    return Fraction(good,total)
def small():
    for m in [1,2,3]:
        cases=[(1,1),(0,1),(1,0)]
        types=[0,1]+[2]*m+[3]*m
        for u,v in cases:
            hits={i for i,t in enumerate(types)if(t<u or 2<=t<2+v)}
            p=brute(len(types),hits,lambda seq:len({types[i]for i in seq}),2)
            assert p==expanded(4,u,v,2,m,True)
            assert abs(float(p)-2**(-expanded(4,u,v,2,m)))<1.e-14
            assert pair_single(4,u,v,2,m,True)==(p,brute_single(len(types),hits,lambda x:types[x],1,2))
    for B,U in [(2,1),(2,2),(3,1),(3,2),(3,3)]:
        K=B;ones={3*j+i for i in [0,1]for j in range(U)}
        def rank(seq):return sum(min(2,sum(t//3==r for t in seq)) for r in range(B))
        assert brute(3*B,ones,rank,K)==triple(B,U,K)
        assert brute_single(3*B,ones,lambda x:x//3,2,K)==triple_single(B,U,K)
    print("28 exhaustive priority permutation tests passed")
def finite():
    from simplexrate import race,law
    pairs=[(1,1,.5),(1,2,.5)];tri=[(2,1,1.)]
    P=law(pairs,.5);T=law(tri,.5);r=race(pairs,.5);t=race(tri,.5)
    rows=[]
    def record(case,B,K,s,k,ref,d,first,other):
        rows.append(dict(case=case,B=B,K=K,opt_forecast=ref['E'],exact_opt=s/B,
             greedy_forecast=d['E'],exact_greedy=k/B,ratio_bits=k-s,
             single_opt=first/B,single_greedy=other/B,single_ratio=other-first))
    def fix(N,A,u):
        return log2(comb(N,A))-log2(comb(N-u,A))
    for B in [32,64,100,200,400,800,1600,3200,6400]:
        k=B//2;u,v=[round(x*B)for x in P['u']]
        h=round(B*P['q'][1])
        s=fix(k,h,v)+fix(k,k-h,u);x=expanded(B,u,v,k)
        x0,x1=pair_single(B,u,v,k)
        assert abs(x-x0)<1.e-7
        y=s-log2((v*h)/(k-v-h+1)+u*(k-h)/(h-u+1))
        record("P2",B,k,s,x,P,r,y,x1)
        if B<=1600:
            U=round(B*T['u'][0])
            p=triple(B,U,B)
            f=triple_single(B,U,B)
            y=fix(B,k,U)-log2((2/3)*(U*k)/(B-U-k+1))
            record("S2",B,B,fix(B,k,U),log2(p.denominator)-log2(p.numerator),T,t,
                   y,log2(f.denominator)-log2(f.numerator))
    with open("tables/quota-finite.csv","w",newline="")as f:
        out=csv.DictWriter(f,fieldnames=rows[0]);out.writeheader();out.writerows(rows)
    for x in rows:print(x['case'],x['B'],*(round(x[y],7)for y in ('exact_opt','exact_greedy','ratio_bits')))
    for name in ('P2','S2'):
        q=[v for v in rows if v['case']==name][-1]
        assert abs(q['exact_opt']-q['opt_forecast'])<.001 and abs(q['exact_greedy']-q['greedy_forecast'])<.001
if __name__=="__main__":small();finite()
