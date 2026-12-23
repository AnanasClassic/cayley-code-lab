"""Restore the same generated parity-check matrices, one at a time."""
from pathlib import Path
import hashlib, json, collections
from inputs import generate
ROOT=Path(__file__).resolve().parent
def digest(raw): return hashlib.sha256(raw).hexdigest()
def cases():
    ref={p:h for h,p in (s.split() for s in (ROOT/'source.sha256').read_text().splitlines())}
    for p in ['sum8192.cpp','inputs.py','bench-plan.json','common-plan.json']:
        assert digest((ROOT/p).read_bytes())==ref[p],p
    groups=collections.defaultdict(dict)
    for host in ['bench','common']:
        plan=json.loads((ROOT/(host+'-plan.json')).read_text())
        for b in plan['blocks']:
            h=b['h']
            assert b['seed'] not in groups[h['id']]
            groups[h['id']][b['seed']]=h
    assert len(groups)==60
    res=[]
    for name,rows in sorted(groups.items()):
        assert sorted(rows)==[151226091,151226127] and rows[151226091]==rows[151226127]
        res.append(rows[151226091])
    assert len({h['sha'] for h in res})==60
    assert len({(h['n'],h['k']) for h in res})==20
    return res
def matrix(h):
    meta,raw=generate(('area26',h['n'],h['k'],int(h['id'][-2:])))
    assert meta==h and digest(raw)==h['sha']
    return raw
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:
        item=next(h for h in cases() if h['id']==sys.argv[1])
        sys.stdout.buffer.write(matrix(item))
    else:
        for item in cases():
            print(item['id'],digest(matrix(item)),flush=True)
