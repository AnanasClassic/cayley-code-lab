"""Four-set two-family construction, independent local proof checks. Uses only the standard library."""
from itertools import combinations,product
from math import comb
from fractions import Fraction as Q
def optimum(n):
    k,r=divmod(n-2,7)
    return comb(n,2)+7*comb(k,2)+r*k-2
def parts(n):
    k,r=divmod(n-2,7)
    b=[k+int(i<r) for i in range(7)]
    p=b[0] if r>=2 else b[-1]
    for _ in range(2):b.remove(p)
    return b+[p+1,p+1]
def template(c,d):
    assert c!=d
    if c>d:c,d=d,c
    if d<5:return 1 if d-c in (1,4) else 2
    if c<5:return 1 if d==5 else 2
    return -1
def seven(n):
    sizes=parts(n)
    assert sum(sizes)==n and sizes[-2]==sizes[-1]>=2
    h=sizes[-1]
    coord=[(c,z) for c,m in enumerate(sizes) for z in range(m)]
    def mark(i,j):
        (c,a),(d,b)=coord[i],coord[j]
        if c==d:return 3
        p=template(c,d)
        if p>0:return p
        if (a-b)%h in (0,1):return 0
        return 1+((a+b)&1)
    return [[mark(i,j) if i<j else 0 for j in range(n)] for i in range(n)]
def check(n):
    s=seven(n);cap=sum(x.bit_count()for row in s for x in row)
    assert cap==optimum(n)
    tally=[0]*7
    for a,b,c,d in combinations(range(n),4):
        count=0
        for x,y in ((s[a][b],s[c][d]),(s[a][c],s[b][d]),(s[a][d],s[b][c])):
            count+=int(bool((x&1)*(y&2)))+int(bool((x&2)*(y&1)))
        assert count>0
        tally[count]+=1
    return tally
def extend(G):
    i=len(G)
    for cols in product((1,2),repeat=i):
        if all(G[a][b]!=cols[c] or G[a][c]!=cols[b] or G[b][c]!=cols[a] for a,b,c in combinations(range(i),3)):
            yield [r+[c]for r,c in zip(G,cols)]+[list(cols)+[0]]
def classify():
    fam=[[]]
    for i in range(1,9):
        fam=[H for G in fam for H in extend(G)]
        print('valid colourings',i,len(fam))
        if i==7:
            assert len(fam)==7*6*12*2
            for G in fam:
                deg=[r.count(1)for r in G]
                u=deg.index(max(deg));v=deg.index(min(deg))
                assert deg[u]>=5 and deg[v]<=1 and deg.count(3)==5
                assert all(G[u][i]==1 and G[v][i]==2 for i in range(7)if i not in (u,v))
                for j in range(7):
                    ext=list(extend([r[:j]+r[j+1:] for a,r in enumerate(G)if a!=j]))
                    assert len(ext)==1+int(j in (u,v))
                    for H in ext:
                        assert all(G[j][k]==H[6][k-(k>j)] or {k,j}=={u,v}for k in range(7)if k!=j)
        if i==8:assert len(fam)==0
def fee(a,b,s):
    if a<=2:return Q(1,a)
    if not s:return Q(1,a)+Q(9,10)*Q(a-1,6)
    return Q(19,10*a)+Q(9,10)*Q((a-1)*(a-2),6*max(b,a-2))
def costs():
    for a in range(1,33):
        worst=min(fee(a,b,s)+fee(b,a,t)for b in range(1,a+1)for s,t in product((0,1),repeat=2))
        if a<=10:print('edge',a,worst)
        assert worst>=1
        if a>=8:assert min(fee(a,a,s)for s in (0,1))>=1
if __name__=='__main__':
    classify();costs();total=0
    for n in range(4,65):
        hist=check(n);total+=sum(hist)
        if n<=11 or n%8==0:print('n, total, reps, distribution:',n,optimum(n),sum(hist),hist[1:])
    print('verified',total,'four-subsets')
