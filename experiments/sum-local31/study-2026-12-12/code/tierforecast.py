"""Planning the ranges from the enumerators only. No H is read or searched."""
import math,itertools,sys,time,statistics
from packholdplan import FAMILIES
from twoweight import dist
from parityjoin import radii
from caplayer import orient
def cost(p,c,B,setting,power):
    spec=FAMILIES[p]
    sizes=[spec[i%len(spec)] for i in range(B)]if spec else []
    l=(0,c-c//2,c)[setting]
    free=l+(6*B if not spec else B if p=='with-free'else 0)
    tab=dist(sizes,24)
    w=[sum(tab[j]*math.comb(free,d-2*j)for j in range(min(len(tab)-1,d//2)+1))for d in range(25)]
    steps=total=0;cap=(1<<power)*7//10-1
    for d in range(3,25):
        if not w[d]:continue
        x,y=radii(d)
        if not sizes:x=d//2;y=d-x
        total+=orient(w[x],w[y],cap,x==y)[0]
        if w[d]>=1<<c:break
        steps=total
    return d,total,steps
if __name__=='__main__':
    for c in tuple(map(int,sys.argv[1:]))or (38,41,44,47,50):
        S=[cost(p,c,b,j,23)for p in FAMILIES for b in (48,68)for j in range(3)]
        print(c,len(S),min(x[0]for x in S),max(x[0]for x in S),
            *[round(v/1e6,2)for v in [statistics.median(x[1]for x in S),max(x[1]for x in S),statistics.mean(x[1]for x in S),statistics.mean(x[2]for x in S)]])
        print([(p,round(max(cost(p,c,b,j,23)[1]for b in (48,68)for j in range(3))/1e6,1))for p in FAMILIES])
