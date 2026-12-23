"""Ordered splits with a selected sequence of checkpoints (block closure)."""
from math import comb
from functools import lru_cache
def range_cost(m,t,a,b,alpha=1,beta=1):
    # Fixed block of ranks a+1 through b, with all compatible paths through its endpoints.
    M=m-t
    assert 0<=a<b<=t and (a,b)!=(0,t)
    if a==0:return alpha*comb(M+b,b)
    if b==t:return beta*comb(M+t-a,t-a)
    total=0
    for y in range(M+1):
        L=alpha*comb(a+y,a)
        if b==a+1:
            total+=min(L,beta*comb(t-b+M-y,t-b))
        else:
            for z in range(y,M+1):
                R=beta*comb(t-b+M-z,t-b)
                total+=comb(z-y+b-a-2,b-a-2)*min(L,R)
    return total
def optimum(m,t,alpha=1,beta=1,gap=None):
    data=[(0,())]
    for b in range(1,t+1):
        data.append(min((data[a][0]+range_cost(m,t,a,b,alpha,beta),data[a][1]+(b,))for a in range(max(int(b==t),b-(gap or t)),b)))
    return data[-1]
if __name__=='__main__':
    import csv
    ok=bad=0
    for row in csv.DictReader(open('tables/ordered-lp-2-13.csv')):
        m,t,a,b=[int(row[x])for x in ('m','t','alpha','beta')]
        v,s=optimum(m,t,a,b)
        if v!=int(row['optimum']):
            print('mismatch',m,t,a,b,v,row['optimum'],s)
            bad+=1
        else:ok+=1
    print(ok,bad)
    for m,t in [(50,5),(50,6),(60,7),(70,8),(72,9),(80,10),(100,12),(40,20),(60,45),(100,50),(100,75)]:
        x,y=optimum(m,t)
        h=optimum(m,t,gap=1)[0]
        print(m,t,round(x/h,5),y,flush=True)
