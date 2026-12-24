"""One common sparse move generator. New code ensembles for matched-work study."""
from prepare import write_case
from mixedplan import modify
from regular import graph,audit
from pathlib import Path
from launch import make
import json
GROUPS=['switched','short','mild','cols','rows','both','tails','strong','QC','layered']
SHAPES=[(3,6,139),(3,9,101),(4,6,131),(4,8,107),(4,10,89),(5,10,83)]
MODES=['e-zero','e-pair','e-center','e-rich','e-log','e-fixed','e-rate','e-corr','e-anti']
def inputs(label='energetic'):
    prev=set()
    for f in Path('.').glob('*.json'):
        if f.stem==label:continue
        p=json.load(open(f))
        if isinstance(p,list):
            for v in p:
                if isinstance(v,dict):prev.add(v.get('rref_sha256',v.get('rref')))
    out=[]
    for i,kind in enumerate(GROUPS):
        for z0,(J,L,z)in enumerate(SHAPES):
            for attempt in range(3):
                seed=208172611+i*10000+z0*100+attempt
                if kind in ('QC','layered'):
                    raw=graph(J,L,z,kind,seed);audit(raw,J,L,z)
                else:raw,_=modify(J,L,z,kind,seed)
                write_case(out,label+f'{len(out):03d}',raw,label,kind,seed,None,'unlabeled')
                v=out[-1];v.update(J=J,L=L,z=z,params={},r=v['n']-v['k'])
                assert v['rref_sha256']not in prev
                prev.add(v['rref_sha256'])
        print(kind,len(out),flush=True)
    Path(label+'.json').write_text(json.dumps(out,indent=2)+'\n')
    make(label,[v['id']for v in out],[47562191,47562192,47562193],MODES,4,518427101,rounds=4096)
if __name__=='__main__':inputs()
