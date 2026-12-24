"""Lower bound for explicitly enumerated projection certificates."""
from pathlib import Path
import math,csv,sys

def covering(n,k,d):
    assert 1<d<=n and 0<k<=n
    def cost(r):
        # j+1>(d-1)*r/n. Integer rounding of the lower bound is allowed.
        j=(d-1)*r//n
        volume=sum(math.comb(r,i)for i in range(j+1))
        return (volume<<(k-r))-1,r,j
    m,r,j=min(cost(a)for a in range(1,k+1))
    return dict(bound=m,rank=r,depth=j,full=cost(k)[0])

def main(out=None):
    rows=[]
    src=[v for v in csv.DictReader(open('tables/fromh-cert.csv'))if v['mode']=='plain']
    examples=list(csv.DictReader(open('tables/split-cert.csv')))
    assert len(src)==len(examples)
    for a,b in zip(src,examples):
        n,k,d=(int(b[x]) for x in ('n','k','d'))
        assert a['weight']==a['lower']==b['d']and a['id']==b['id']
        q=dict(id=b['id'],n=n,k=k,d=d,local=int(a['examined']),**covering(n,k,d))
        rows.append(q)
        print(*q.values())
    if out:
        with open(out,'w',newline='')as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':main(*sys.argv[1:])

