import json,random,concurrent.futures as cf
from pathlib import Path as P
from qpanel import native,verify
import qdist
import qpanel
qpanel.now=qdist.clock
D=P('results/pilot140final'); D.mkdir(exist_ok=True)
H=[r for r in json.load(open('ghcheck/benchmarks.json')) if r['group'] in ('CodeTables','LDPC')]
assert len(H)==140
spec=json.load(open('results/web171/plan.json'))['methods']['local']
def path(r):return P('ghcheck/H')/(r['id']+'.txt')
def init():
    qdist.equivalence(path(H[0]))
    for m in ('QDistEvol','QDistRndMW'): qdist.run(path(H[0]),m,7,.05)
    native(P('build'),path(H[0]),spec,'local',7,.05)
def run(job):
    r,seed=job
    p=path(r);data=p.read_bytes()
    methods=['local','QDistEvol','QDistRndMW']
    random.Random(r['id']+str(seed)).shuffle(methods)
    for m in methods:
        out=D/f"{r['id']}-{seed}-{m}.json"
        if out.exists():continue
        e,c,t=native(P('build'),p,spec,m,seed,.25) if m=='local' else qdist.run(p,m,seed,.25)
        assert e and t>0,(m,r["id"],t)
        verify(dict(sha256=r['H_sha256'],n=r['n'],id=r['id']),data,e,t)
        out.write_text(json.dumps(dict(id=r['id'],seed=seed,m=m,events=e,elapsed=t,counts=c,order=methods,H=r['H_sha256'])))
if __name__=='__main__':
    jobs=[(r,s) for r in H for s in range(271101,271104)]
    random.Random(1028).shuffle(jobs)
    with cf.ProcessPoolExecutor(4,initializer=init)as pool:list(pool.map(run,jobs))
