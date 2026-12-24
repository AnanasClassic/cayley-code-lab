"""Independent arithmetic and exhaustive tests for adaptive ordered split ranks."""
from math import comb
from itertools import combinations
def sizes(m,t,j,y):
    return comb(j+y-1,j-1),comb(m-j-y,t-j)
def threshold(m,t,j,ratio=100):
    M=m-t
    if j==1:return M+1
    if j==t:return 0
    a=ratio if j<=t//2 else 100
    b=ratio if j>t//2+1 else 100
    return sum(a*x<=b*y for x,y in (sizes(m,t,j,v)for v in range(M+1)))
def exact(m,t):
    b=[None]+[threshold(m,t,j)for j in range(1,t+1)]
    cost=sum(min(sizes(m,t,j,y))for y in range(m-t+1)for j in range(1,t+1))
    volume=sum(comb(j+b[j]-1,j)+comb(m-j-b[j+1],t-j)for j in range(1,t))
    assert volume==cost and all(b[j]>=b[j+1]for j in range(1,t))
    return b,cost
def antichain(m,t):
    # Strictly increasing j and strictly decreasing y. Dynamic programming in O(mt).
    prev=[0]*(m-t+2)
    for j in range(1,t+1):
        curr=prev.copy()
        for y in range(m-t,-1,-1):
            curr[y]=max(curr[y+1],prev[y],min(sizes(m,t,j,y))+prev[y+1])
        prev=curr
    return prev[0]
from functools import lru_cache
@lru_cache(maxsize=16384)
def constrained(m,t,ratio=100,budget=5000000):
    h=t//2;M=m-t;first=max(t-8,1);last=min(t-1,8)
    if not M:first=last=h
    b={j:max(1,min(M,threshold(m,t,j,ratio)))for j in range(first+1,last+1)}
    b[first]=M+1;b[last+1]=0
    for j in range(first+1,h+1):b[j]=max(b[j],b[h+1])
    for j in range(h+2,last+1):b[j]=min(b[j],b[h+1])
    for j in range(first,h+1):
        if j>first:b[j]=min(b[j],b[j-1])
        while comb(b[j]+j-1,j)>budget:b[j]-=1
    for j in range(last,h,-1):
        if j<last:b[j+1]=max(b[j+1],b[j+2])
        while comb(m-j-b[j+1],t-j)>budget:b[j+1]+=1
    if h+1<=last:b[h+1]=min(b[h],max(b[h+2],b[h+1]))
    assert b[first]==M+1 and b[last+1]==0
    assert all(1<=b[j]<=M for j in range(first+1,last+1))
    lists=[]
    for j in range(first,last+1):
        assert b[j]>=b[j+1]
        l,r=sorted((comb(j+b[j]-1,j),comb(m-j-b[j+1],t-j)))
        assert 1<=l<=budget
        lists.append((l,r))
    return sum(x for x,y in lists),sum(y for x,y in lists),max(x for x,y in lists)
def all_supports(N=16):
    cases=words=0
    for m in range(2,N+1):
        for t in range(2,m+1):
            b,C=exact(m,t)
            assert antichain(m,t)<=C
            left=set();right=set()
            for S in combinations(range(1,m+1),t):
                opts=[j for j in range(1,t)if S[j-1]-j<b[j]and S[j]-j-1>=b[j+1]]
                assert len(opts)==1
                j=opts[0];words+=1
                for i in range(1,j+1):left.add(S[:i])
                for i in range(j,t):right.add(S[i:])
            assert C==len(left)+len(right),(m,t,C,len(left)+len(right))
            cases+=1
    print('ordered libraries',cases,'size pairs',words,'supports')
def ilp(nmax=8):
    # No threshold constraint in the optimization. A binary variable for every
    # library record and every support/split. Test additional closure constraints.
    import numpy as np
    from scipy.optimize import milp,LinearConstraint,Bounds
    from scipy.sparse import lil_matrix
    import csv
    out=[]
    for m in range(2,nmax+1):
        for t in range(2,m+1):
            support=list(combinations(range(m),t))
            idx={};c=[];trie=[];cost=[]
            def number(key,val):
                if key not in idx:idx[key]=len(idx);cost.append(val)
                return idx[key]
            for S in support:
                ys=[]
                for j in range(1,t):
                    s=number(('y',S,j),0);ys.append(s)
                    for tag,a,pre in [('l',S[:j],S[:j-1]),('r',S[j:],S[j+1:])]:
                        x=number((tag,a),1)
                        c.append(({x:1,s:-1},0))
                        if pre:trie.append(({number((tag,pre),1):1,x:-1},0))
                c.append(({y:1 for y in ys},1))
            C=exact(m,t)[1];A=antichain(m,t);opt=[]
            for sense in (False,True):
                constraints=c+trie if sense else c
                mat=lil_matrix((len(constraints),len(idx)));rhs=[]
                for i,(v,r)in enumerate(constraints):
                    for j,y in v.items():mat[i,j]=y
                    rhs.append(r)
                res=milp(cost,integrality=np.ones(len(idx)),bounds=Bounds(0,1),
                         constraints=LinearConstraint(mat.tocsc(),rhs,np.inf),
                         options={'mip_rel_gap':0.0,'time_limit':30})
                assert res.status==0,(m,t,res.message)
                opt.append(round(res.fun))
            assert opt[1]==C and A<=opt[0]<=C,(m,t,C,A,opt)
            out.append((m,t,A,*opt,C));print(out[-1],flush=True)
    with open('tables/trie-ilp.csv','w',newline='')as f:
        csv.writer(f).writerows([('m','t','antichain_lb','ordered','closed','formula'),*out])
def table():
    import csv,math
    sizes0=[(57,6),(67,7),(72,8),(79,8),(80,8),(89,9),(99,10),(100,10),(110,12),(160,16),(320,32),(640,64),(1280,128)]
    with open('tables/cut-path.csv','w',newline='')as f:
        writer=csv.writer(f)
        writer.writerow(['m','t','V','A_lb','classical','colex','peak','balanced_over_V','colex_over_V','V_over_sqrt','V_over_A'])
        for m,t in sizes0:
            b,C=exact(m,t);A=antichain(m,t)
            l=m//2;rot=l if m%2==t%2==0 else m
            mb=rot*min(comb(l,p)+comb(m-l,t-p) for p in (t*l//m,(t*l+m-1)//m))
            colex=min(comb(m-t+j,j)+comb(m-j,t-j) for j in range(1,t))
            peak=max(min(comb(j+b[j]-1,j),comb(m-j-b[j+1],t-j))for j in range(1,t))
            writer.writerow([m,t,C,A,mb,colex,peak,mb/C,colex/C,C/(2*math.sqrt(comb(m,t))),C/A])
if __name__=='__main__':
    all_supports(18)
    table()
    ilp()
