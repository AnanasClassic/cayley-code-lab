from functools import lru_cache as memo
from itertools import combinations_with_replacement
def transpose(a):
    return tuple(sum(u>j for u in a)for j in range(max(a,default=0)))
def peel(a,C):
    @memo(None)
    def f(a):
        if not a:return 0
        def g(a):return min(C,len(a))+a[0]+f(a[C:])
        return min(g(a),g(transpose(a)))
    return f(a)
def solve(a,C,goal='relax'):
    # Try all orientations and pay lower bound on each side per activity.
    m,n=len(a),a[0];ids=[(i,j)for i,d in enumerate(a)for j in range(d)]
    optimum=peel(a,C)
    sel=None
    for s in range(1<<len(ids)):
        rows=[0]*m;columns=[0]*n
        for k,(i,j)in enumerate(ids):
            if s>>k&1:columns[j]+=1
            else:rows[i]+=1
        L=sum((v+C-1)//C+(v<x)for v,x in zip(rows,a))
        if L+n>=optimum:continue
        L+=sum((v+C-1)//C+(v<x)for v,x in zip(columns,transpose(a)))
        if L<optimum:
            optimum=L;sel=(rows,columns,s)
    return optimum,sel
def exact(a,C):
    m,n=len(a),a[0]
    masks={}
    for l in range(1,1<<m):
        for r in range(1,1<<n):
            if min(l.bit_count(),r.bit_count())>C:continue
            val=l.bit_count()+r.bit_count();u=0
            for i,d in enumerate(a):
                if l>>i&1:u|=(r&((1<<d)-1))<<(n*i)
            if u:masks[u]=min(masks.get(u,10**6),val)
    ways={i:[]for i in range(n*m)}
    for mask,v in masks.items():
        for i in ways:
            if mask>>i&1:ways[i].append((mask,v))
    @memo(None)
    def solver(u):
        if not u:return 0
        return min(v+solver(u&~mask)for mask,v in ways[u.bit_length()-1])
    return solver(sum(((1<<d)-1)<<(i*n) for i,d in enumerate(a)))
if __name__=='__main__':
    for s in range(3,19):
        for m in range(2,min(s,7)):
            for a in combinations_with_replacement(range(1,m+1),m):
                if sum(a)!=s:continue
                a=a[::-1]
                for C in range(2,a[0]):
                    low,info=solve(a,C)
                    if info:
                        print('gap',a,C,low,peel(a,C),info,flush=True)
                        v=exact(a,C)
                        if v!=peel(a,C):print('exact gap',a,C,v,flush=True);raise SystemExit
        print('s',s,flush=True)
