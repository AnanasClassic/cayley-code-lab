from hidden import P,S,C,R,Q,A,U,H
from sparserun import inputs
from stats import data,META,weight
from pathlib import Path
import math,csv,statistics as st,hashlib
from recognize import parse,rref
from analysis import write
def audit():
    inputs('hidden');p,r=data('hidden')
    assert len(r)==810
    for name in sorted(set(a['name']for a in r)):
        raw=Path('inputs',name+'-raw.txt').read_bytes()
        assert hashlib.sha256(raw).hexdigest()==META[name]['raw_sha256']
        n,h=parse(raw.decode())
        a,b=parse(Path('inputs',name+'.txt').read_text())
        assert a==n and rref(h)==rref(b)
    rows=[]
    for mode in (R,Q,U):
        for x in r:
            if x['method']!=mode:continue
            u=x['counts'];z=u['recovery'];d=META[x['name']]
            ok=z[1]=='1'
            if ok:assert int(z[3])==d['J'] and int(z[4])==d['L']
            rows.append(dict(name=x['name'],seed=x['seed'],family=d['family'],J=d['J'],L=d['L'],method=mode,success=int(ok),same=int(u.get('exact_set',False)),steps=int(z[2]),millis=u['preprocess']*1e3,weight=weight(x,4)))
    res=[]
    for mode in (R,Q,U):
        v=[a for a in rows if a['method']==mode];ms=sorted(a['millis']for a in v)
        u=dict(method=mode,n=len(v),success=sum(a['success']for a in v),identical=sum(a['same']for a in v),mean_steps=st.mean(a['steps']for a in v),median_steps=st.median(a['steps']for a in v),median_ms=st.median(ms),p95_ms=ms[math.ceil(.95*len(ms))-1],max_ms=max(ms))
        res.append(u);print(u,flush=True)
    write('recovery',rows);write('recovery-summary',res)
if __name__=="__main__":audit()
