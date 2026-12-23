"""Retain verified short circuits and lower the priority of positions already linked."""
import random
from twopass import sweep,Union
def discover(G,P=8,rounds=6,seed=8917,policy='rank'):
    rng=random.Random(seed)
    n=len(G);order=list(range(n));edges=set();u=Union(n);count=[]
    for j in range(rounds):
        if j>0:
            order=list(range(n))
            if j>1 or policy=='random':rng.shuffle(order)
            if policy=='rank':
                order.sort(key=lambda i:u.size[u.find(i)])
            elif policy=='cyclic':
                d=n*j//rounds;order=list(range(d,n))+list(range(d))
            elif policy!='random':raise KeyError(policy)
        piv,new,_=sweep(G,order,P)
        for e in new:
            if len(e)>=2:
                edges.add(tuple(sorted(e)))
                for t in e[1:]:u.join(e[0],t)
        count.append(len(edges))
    covered=set();groups=[]
    for e in sorted(edges,key=lambda v:(len(v),v)):
        if not covered.intersection(e):groups.append(e);covered.update(e)
    return groups,count
