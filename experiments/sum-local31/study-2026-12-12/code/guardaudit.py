"""Independent exact check using arbitrary-precision integers and a one-pass dictionary."""
from companion import light_relations,restricted
from coveraudit import gen
from pathlib import Path
import json
from functools import lru_cache
from collections import Counter
@lru_cache(maxsize=None)
def exact(name):
    n,h,g,c=gen(Path('inputs',name+'.txt').read_bytes())
    zone=light_relations(c);B={};lower=[];kernel=restricted(h,zone)
    for r in h:
        while r&zone:
            i=(r&zone).bit_length()-1
            if i in B:r^=B[i]
            else:B[i]=r;break
        else:lower.append(r)
    outer=[j for j in range(n)if not (zone>>j&1)]
    col={j:sum(((v>>j)&1)<<i for i,v in enumerate(lower))for j in outer}
    count=[0]*5;best=1025;words=set()
    def emit(idx):
        nonlocal best
        x=sum(1<<j for j in idx)
        for j in sorted(B):
            if (B[j]&x).bit_count()%2:x|=1<<j
        for i in range(1<<len(kernel)):
            if i:x^=kernel[(i&-i).bit_length()-1]
            if not x:continue
            assert not x in words and all(not (q&x).bit_count()%2 for q in h)
            assert (x&~zone).bit_count()==len(idx)
            words.add(x);count[len(idx)]+=1;best=min(best,x.bit_count())
    assert len(kernel)<=16
    emit(())
    lookup={}
    for j in outer:
        if col[j]==0:emit((j,))
        if col[j]in lookup: 
            for a,b in lookup[col[j]]:emit((a,b,j))
        for i in outer:
            if i>=j:break
            tag=col[i]^col[j]
            if tag==0:emit((i,j))
            if tag in lookup:
                for a,b in lookup[tag]:
                    if b<i:emit((a,b,i,j))
        for i in outer:
            if i>=j:break
            tag=col[i]^col[j]
            lookup.setdefault(tag,[]).append((i,j))
    return zone,len(kernel),best,tuple(count)
def main():
    H=json.load(open('guardhold.json'))
    rows=[]
    for a in H:
        zone,b,w,c=exact(a['id']);z=a['params']
        assert zone.bit_count()==2*z['added']
        if z['projected']is not None and z['projected']<=4:assert w<=z['inserted']
        rows.append((a['id'],b,w,c))
    print(len(rows),'kernels',Counter(x[1]for x in rows),'nonempty cuts',sum(x[2]<=1024 for x in rows))
    Path('tables/guardhold-exact.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=="__main__":main()
