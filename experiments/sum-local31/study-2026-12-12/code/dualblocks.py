"""Dual feasibility for independent transitions of a monotone block schedule."""
from math import comb
from blocklib import optimum
def masses(m,t,a,b,c,alpha=1,beta=1):
    # adjacent blocks [a+1..b] and [b+1..c] are described by last and first gap
    M=m-t;left=[0]*(M+1);right=[0]*(M+1)
    for y in range(M+1):
        for x in (range(y+1)if b-a>1 else [y]):
            cnt=1 if b-a==1 else comb(y-x+b-a-2,b-a-2)
            l=alpha*comb(a+x,a)
            if not a or l<=beta*comb(t-b+M-y,t-b):left[y]+=cnt*l
    for z in range(M+1):
        for x in (range(z,M+1)if c-b>1 else [z]):
            cnt=1 if c-b==1 else comb(x-z+c-b-2,c-b-2)
            r=beta*comb(t-c+M-x,t-c)
            if c==t or r<alpha*comb(b+z,b):right[z]+=cnt*r
    return left,right
def transport(L,R,a,c,t,alpha=1,beta=1):
    import networkx as nx
    G=nx.DiGraph()
    for y,l in enumerate(L):
        if l:G.add_edge('s',('l',y),capacity=l)
    for z,r in enumerate(R):
        if r:G.add_edge('s',('r',z),capacity=r)
    demand=sum(L)+sum(R)
    for y,l in enumerate(L):
        if not l:continue
        for z,r in enumerate(R):
            if r and y<=z:
                G.add_edge(('l',y),(y,z),capacity=demand)
                G.add_edge(('r',z),(y,z),capacity=demand)
                # capacity appropriate to singleton blocks. Endpoints special.
                G.add_edge((y,z),'t',capacity=min(l if c<t else demand,r if a else demand))
    if 't'not in G:return demand,([],[])
    value,part=nx.minimum_cut(G,'s','t')
    return demand-value,([y for y in range(len(L))if ('l',y)in part[0]],[z for z in range(len(R))if ('r',z)in part[0]])
if __name__=='__main__':
    import sys
    for m in range(3,int(sys.argv[1])+1):
        for t in range(3,m+1):
            cost,scheme=optimum(m,t)
            if len(scheme)<t:continue
            for b in range(1,t):
                vals=masses(m,t,b-1,b,b+1)
                d,cut=transport(*vals,b-1,b+1,t)
                if d:
                    print('FAIL',m,t,b,d,cut,vals,flush=True)
