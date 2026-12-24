from veilcases import *
from pathlib import Path
import sys
CONFIGS=[(3,7,97),(4,9,83),(5,8,97),(5,11,73),(6,10,89),(6,13,71),(7,11,79),(7,12,83),(8,13,73)]
MIXES=[(0,0),(0,5),(0,12),(9,9)]
def create(label='rebuildhold',verify=False):
    prev=set()
    if not verify:
        for f in Path('.').glob('*.json'):
            if f.stem==label:continue
            vs=json.loads(f.read_bytes())
            if type(vs)==list:
                for v in vs:
                    if isinstance(v,dict):prev.add(v.get('rref_sha256',v.get('rref')))
    records=[]
    for i,g in enumerate(GROUPS):
        for j,(J,L,z) in enumerate(CONFIGS):
            for t,(remove,extra) in enumerate(MIXES):
                n=L*z;seed=577407012+i*100000+j*1000+t
                rows=example(J,L,z,g,seed);before=len(rows)
                if remove:
                    rng=Random(seed+372801)
                    droplist=set(rng.sample(range(before),round(before*remove/100)))
                    rows=[x for c,x in enumerate(rows)if c not in droplist]
                v=present(label,len(records),n,rows,g,round(n*extra/100),seed+128614,J=J,L=L,z=z,pct=extra,source=seed,
                     cut=remove,deleted=before-len(rows),shape=j,mix=t)
                assert v['rref_sha256']not in prev and v['r']<=768 and v['n']<=1024
                prev.add(v['rref_sha256']);records.append(v)
        print(g,len(records),flush=True)
    file=Path(label+'.json')
    if verify or file.is_file():assert records==json.loads(file.read_bytes())
    else:file.write_text(json.dumps(records,indent=2)+'\n')
    print([(a,min(v[a]for v in records),max(v[a]for v in records))for a in('n','k','r')])
if __name__=="__main__":create(verify='--verify'in sys.argv)
