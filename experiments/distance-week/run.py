"""Run from a directory containing H/ and results.jsonl from distance.zip."""
import os, sys, json, time, traceback, hashlib
from pathlib import Path
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[key]='1'
Path('tmp').mkdir(exist_ok=True)
os.environ['MPLCONFIGDIR']=str(Path('tmp').resolve())
import numpy as np
from codedistance import codeDistance
print('imported',flush=True)
methods={'QDistRndMW':'QDistRndMW','QDistEvol':'QDistEvol','BP-OSD':'decoderDist',
         'GEStim':'GraphLikeErrorStim','CCStim':'ColourCodeDistStim','UEStim':'UndetectableErrorStim','SCIP':'MIPDist'}
root=Path(os.environ.get('DATA','.'))
cases=list(map(json.loads,(root/'results.jsonl').read_text().splitlines()))
def matrix(case):
    data=(root/'H'/(case['id']+'.txt')).read_bytes()
    assert hashlib.sha256(data).hexdigest()==case['H_sha256']
    return np.array([list(x) for x in data.decode().splitlines()],dtype=np.uint8)
def save(method,case,record):
    path=Path('rows')/method/(case['id']+'.json')
    path.parent.mkdir(parents=True,exist_ok=True)
    record.update(method=method,id=case['id'])
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(record))
    tmp.replace(path)
    print(method,case['id'],record.get('weight'),record['status'],round(record['seconds'],3),flush=True)
def verified(h,weight,word):
    bits=np.asarray(word).reshape(-1)
    if len(bits)!=h.shape[1] or not np.isin(bits,[0,1]).all() or int(bits.sum())!=weight or weight<=0 or np.any((h@bits)%2):
        raise ValueError(f'Invalid witness for weight {weight}')
    return (np.flatnonzero(bits)+1).tolist()
def run(method,case):
    short=method=='BP-100'
    key='BP-OSD' if short else method
    h=matrix(case)
    params=dict(LOCheck=0,iterCount=100 if short else 10000,maxTime=5,nThreads=1,sMut=.2,pMut=6.0 if key=='QDistRndMW' else 2.0)
    start=time.monotonic()
    res=codeDistance(h,method=methods[key],params=params,seed=347)
    record=dict(seconds=time.monotonic()-start,status='no_word')
    w=int(res['d'])
    if w and np.any(res['L']):
        record.update(weight=w,support=verified(h,w,res['L']),status='word')
    if key in ['QDistEvol','QDistRndMW','BP-OSD']:
        record.update(trials=int(res['T']),at_returned_weight=int(res['R']))
    save(method,case,record)
if __name__=='__main__':
    for method in sys.argv[1:]:
        for i,case in enumerate(cases):
            if i%int(os.getenv('PARTS',1))!=int(os.getenv('PART',0)):continue
            if (Path('rows')/method/(case['id']+'.json')).exists():continue
            try:run(method,case)
            except Exception:
                print(method,case['id'],flush=True)
                traceback.print_exc()
