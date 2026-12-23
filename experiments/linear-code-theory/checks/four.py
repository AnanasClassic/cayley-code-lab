"""Tiny finite model of four lists. The addresses here are just labels in F_2^2."""
from itertools import product
from collections import Counter
from fractions import Fraction as F


def fixed_pairs(labels, left):
    i0=0 if left else 4
    return [(i,j,labels[i]^labels[j]) for i in range(i0,i0+2) for j in range(i0+2,i0+4)]


def run():
    moments=Counter()
    groups=Counter()
    processed=chunks=0
    peak=largest=0
    for labels in product(range(4),repeat=8):
        left=fixed_pairs(labels,True)
        right=fixed_pairs(labels,False)
        direct={(i,j,u,v) for i,j,x in left for u,v,y in right if x==y}
        grouped=set()
        prefix_count=0
        read_right=0
        for high in (0,1):
            L=[q for q in left if q[2]//2==high]
            R=[q for q in right if q[2]//2==high]
            groups[len(L),len(R)]+=1
            prefix_count+=len(L)*len(R)
            largest=max(largest,len(L))
            for start in range(0,max(1,len(L)),2):
                part=L[start:start+2]
                peak=max(peak,len(part))
                chunks+=1
                read_right+=len(R)
                for u,v,y in R:
                    for i,j,x in part:
                        if y%2==x%2:
                            assert (i,j,u,v) not in grouped
                            grouped.add((i,j,u,v))
        assert read_right<=4+F(prefix_count,2)
        assert direct==grouped
        moments['prefix']+=prefix_count
        moments['matches']+=len(direct)
        moments['squares']+=len(direct)**2
        processed+=1
    assert peak==2 and largest==4 and processed==4**8
    e=F(moments['matches'],processed)
    v=F(moments['squares'],processed)-e**2
    f=F(moments['prefix'],processed)
    assert (f,e,v)==(8,4,3)
    return dict(assignments=processed,group_pairs=sum(groups.values()),left_chunks=chunks,
                largest_left_group=largest,buffer_limit=peak,
                mean_prefix=str(f),mean_matches=str(e),variance_matches=str(v),errors=0)


if __name__=='__main__':
    import json
    assert __debug__
    print(json.dumps(run(),indent=2))

