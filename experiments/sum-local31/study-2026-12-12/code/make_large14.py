from freeze_scale_v1 import regular,generate,canonical,digest
import random,json
from pathlib import Path
root=Path('rc14');(root/'largeH').mkdir(exist_ok=True)
out=[]
for f in ['dense','regular','irregular']:
 for q in [1,2,3]:
  for j in range(2):
   n=960;k=n*q//4;m=n-k;seed=180000+1000*len(out)
   if f!='irregular':b,_=generate(n,k,f,seed)
   else:
    rng=random.Random(seed)
    for _ in range(100):
     rows=regular(n,m,rng);cols=list(range(n));rng.shuffle(cols)
     for a,c in zip(cols[:n//4],cols[n//4:n//2]):
      opts=[v for v,x in enumerate(rows)if x>>a&1 and not x>>c&1]
      if not opts:break
      rows[rng.choice(opts)]^=(1<<a)|(1<<c)
     else:
      b=''.join(f'{r:0{n}b}\n'for r in rows).encode()
      if canonical(b)[1]==m and len(set(zip(*b.splitlines())))==n:break
    else:raise Exception
   nn,r,sha=canonical(b);assert nn==n and r==m
   i=f'large-{f}-{n}-{k}-{j:02d}';(root/'largeH'/(i+'.txt')).write_bytes(b)
   out.append(dict(id=i,family=f,n=n,k=k,seed=seed,sha256=digest(b),rref_sha256=sha))
assert len(set(x['rref_sha256'] for x in out))==18
(root/'larger.json').write_text(json.dumps(out))
