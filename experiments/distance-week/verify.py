"""Validate all archived witnesses directly against the original binary H."""
from pathlib import Path
import hashlib,json,collections,sys
root=Path(__file__).resolve().parent
records=json.loads((Path(sys.argv[1]) if len(sys.argv)>1 else root/'benchmarks.json').read_text())
if len(records)!=171 or len({r['id'] for r in records})!=171:
    raise ValueError('Expected 171 distinct codes')
counts=collections.Counter()
for r in records:
    raw=(root/'H'/(r['id']+'.txt')).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=r['H_sha256']:
        raise ValueError(r['id'])
    h=raw.decode().splitlines()
    if len(h)!=r['n']-r['k'] or any(len(s)!=r['n'] or set(s)-set('01') for s in h):
        raise ValueError(r['id'])
    if r['group']!='Legacy':
        g=(root/'G'/(r['id']+'.txt')).read_text().splitlines()
        if len(g)!=r['k'] or any(len(s)!=r['n'] or set(s)-set('01') for s in g):
            raise ValueError((r['id'],'G shape'))
        def basis(rows):
            piv={}
            for row in rows:
                v=int(row,2)
                while v and v.bit_length() in piv:v^=piv[v.bit_length()]
                if not v:raise ValueError((r['id'],'dependent rows'))
                piv[v.bit_length()]=v
            return list(piv.values())
        H,G=basis(h),basis(g)
        if any((u&v).bit_count()%2 for u in H for v in G):
            raise ValueError((r['id'],'G H transpose'))
    for method,run in r['local'].items():
        w=run.get('weight')
        if run['status'] not in ('completed','timeout','word','no_word') or run['seconds']<0:
            raise ValueError((r['id'],method,'invalid status or duration'))
        if (w is not None and not 0<w<=r['n']) or (run['status'] in ('completed','word') and not w):
            raise ValueError((r['id'],method,'invalid weight'))
        if w and r['exact'] and w<r['reference']:
            raise ValueError((r['id'],method,'below reference'))
        if run['status']=='completed' and r['exact'] and w!=r['reference']:
            raise ValueError((r['id'],method,'exact disagreement'))
        if 'support' not in run:
            if w and method not in ('BZ5','BZ-vector','GUAVA','GUAVA-MW','Magma') and not method.startswith('Table1'):
                raise ValueError((method,'missing witness'))
            continue
        ix=run['support']
        if not (len(set(ix))==len(ix)==w>0 and min(ix)>=1 and max(ix)<=r['n']
                and all(sum(int(row[i-1]) for i in ix)%2==0 for row in h)):
            raise ValueError((r['id'],method))
        counts[method]+=1
print('Verified nonzero words:',sum(counts.values()),dict(counts))
index={r['id']:r for r in records}
for filename,first in [('pairs.jsonl',1001),('timed.jsonl',2001)]:
    expected={(name,s,p) for name in ['BZ_23','H-100','H-102','H-111','H-206','H-208'] for s in range(first,first+10) for p in (0,5)}
    for line in (root/filename).read_text().splitlines():
        x=json.loads(line)
        name=x['id']
        expected.remove((name,x['seed'],x['pairs']))
        r=index[name]
        h=(root/'H'/(name+'.txt')).read_text().splitlines()
        ix=x['support']
        if not (len(set(ix))==len(ix)==x['weight']>=r['reference'] and min(ix)>0 and max(ix)<=r['n'] and x['seconds']>0 and all(sum(int(row[i-1]) for i in ix)%2==0 for row in h)):
            raise ValueError((filename,name,x['seed']))
    if expected:raise ValueError((filename,'missing trials'))
    print(filename,120,'verified words')
