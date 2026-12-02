"""Fix queries before training. Prior certificates serve only to check reachability and construct diagnostic suffixes."""
import gzip,sys
from common import *
h,cols,perm=matrix()
anchors=random.Random(610984).sample(range(100,200),32)
rng=random.Random(234516);queries=[]
with gzip.open(sys.argv[1],'rt') as f:
    words=[int(s.split()[4],16) for s in f if s.split()[1]=='0']
rng.shuffle(words);used=set()
for anchor in anchors:
    w=next(w for w in words if w not in used and w>>perm[anchor]&1)
    used.add(w);assert w.bit_count()==32 and all((w&r).bit_count()%2==0 for r in h)
    path=[i for i,p in enumerate(perm) if i!=anchor and w>>p&1]
    rng.shuffle(path);assert xor_indices(cols,path)==cols[anchor]
    queries.append(dict(anchor=anchor,witness=f'{w:050x}',route=path))
(ROOT/'queries.json').write_text(json.dumps(queries,indent=2)+'\n')
