import gzip,sys
from common import *
h,cols,perm=matrix()
order=list(range(100,200));random.Random(45832).shuffle(order)
splits={'train':order[:32],'validation':order[32:48],'test':order[48:]}
seen=set()
for fn in sys.argv[1:]:
    with gzip.open(fn,'rt') as f:
        for line in f:seen.add(int(line.split()[4],16))
assert all(w.bit_count()==32 and all((w&r).bit_count()%2==0 for r in h) for w in seen)
words=sorted(seen);rng=random.Random(63289);rng.shuffle(words)
output={}
for name,anchors in splits.items():
    samples=[]
    for rep in range({'train':10,'validation':2,'test':2}[name]):
        for a in anchors:
            while True:
                w=words.pop()
                if w>>perm[a]&1:break
            support=[i for i,p in enumerate(perm) if i!=a and w>>p&1]
            rng.shuffle(support);samples.append(dict(a=a,w=f'{w:050x}',route=support))
    output[name]=dict(anchors=anchors,samples=samples)
(ROOT/'split.json').write_text(json.dumps(output,separators=(',',':'))+'\n')
