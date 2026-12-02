from pathlib import Path
import hashlib,json
from common import *
if __name__=='__main__':
    expected=json.loads((ROOT/'SHA256.json').read_text())
    for name,sha in expected.items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==sha,name
    h,cols,perm=matrix()
    data=json.loads((ROOT/'results/reachability.json').read_text())
    assert set(map(int,data))==set(range(100,200))
    for a,w in data.items():
        w=int(w,16)
        assert w>>perm[int(a)]&1 and w.bit_count()==32 and all((w&r).bit_count()%2==0 for r in h)
    q=read_queries()[0]
    ctl=json.loads((ROOT/'results/positive_control.json').read_text());a=q['anchor']
    ids=[k+(k>=a) for k in ctl['path']]
    assert ctl['anchor']==a and ctl['word']==q['witness'] and len(ids)==len(set(ids))==31
    assert xor_indices(cols,ids)==cols[a]
    assert int(ctl['word'],16)==(1<<perm[a])^sum(1<<perm[j] for j in ids)
    print('Release digests, graph reachability for all 100 anchors and the positive control verified.')
