from pathlib import Path
import json,math,random,hashlib,collections
from coveraudit import gen,rank
src=json.loads(Path(__file__).with_name('generators.json').read_text())
NAMES={int(n):(v['k'],v['u'],v['sha'])for n,v in src.items()}
PREV={111:4292,152:6460,172:6536}
def generator(n):
    k,u,sha=NAMES[n];items=src[str(n)]
    bases=[int(x,16)for x in items['blocks']]
    assert bases[0]==1 and k*len(bases)==n
    for v in bases:
        assert v==sum(1<<((u*i)%k)for i in range(k) if v>>i&1)
        assert rank(rotate(v,k,j)for j in range(k))==k
    g=[sum(rotate(b,k,j)<<(k*i)for i,b in enumerate(bases))for j in range(k)]
    z=('\n'.join(format(row,'x') for row in g)+'\n').encode()
    assert digest(z)==items['g_sha']
    return g,items['published_distance']
