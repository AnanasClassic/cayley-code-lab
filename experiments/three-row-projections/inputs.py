import hashlib
from prepare import ROOT,rref
def get_input(c,layout,seed):
    data=(ROOT/'matrices'/(c['name']+'.txt')).read_bytes()
    if hashlib.sha256(data).hexdigest()!=c['sha256']:raise ValueError('matrix digest mismatch')
    rows=[int(line[::-1],2) for line in data.decode().splitlines()]
    order=list(range(c['n']))
    if layout=='permuted':
        # Hash sorting is portable and preserves a deterministic bijection.
        order.sort(key=lambda j:hashlib.sha256(f"{c['name']}/{seed}/{j}".encode()).digest())
    reordered=[sum(((row>>j)&1)<<i for i,j in enumerate(order)) for row in rows]
    reduced,pivot=rref(reordered,c['n']);free=[j for j in range(c['n']) if j not in pivot]
    cols=[sum(((row>>j)&1)<<i for i,row in enumerate(reduced)) for j in free]
    width=(len(pivot)+3)//4
    text=f'{len(pivot)} {len(free)}\n'+''.join(f'{v:0{width}x}\n' for v in cols)
    return rows,[order[i] for i in pivot+free],text
