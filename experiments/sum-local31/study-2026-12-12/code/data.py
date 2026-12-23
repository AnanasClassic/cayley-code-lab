"""Generate cases locally so the executable only sees H, seed and resource limits."""
import json,zipfile,random,math
from pathlib import Path
import prepare as io
# The dev group spans different rates. No entries are reused as fresh test instances.
DIMS=[(256,128),(256,160),(320,120),(320,160),(320,200),(384,192),(400,250),(448,168),(448,224),(480,288)]
def make():
    Path('inputs').mkdir(exist_ok=True)
    old=set(Path('source/old-rref.txt').read_text().split())
    old.update(z['rref_sha256'] for z in json.loads(Path('source/old.json').read_text()))
    a=[]
    with zipfile.ZipFile("source/benchmarks.zip") as f:
        for m in json.loads(f.read('benchmarks.json')):
            name=m['id']; group=m['group']
            if m['n']<98 or name.startswith('dense-'):continue
            raw=f.read('H/'+name+'.txt')
            assert io.digest(raw)==m['H_sha256']
            if io.canonical(raw)[2] in {v['rref_sha256'] for v in a}:
                print('skip duplicate',name);continue
            io.write_case(a,name,raw,'public',group,'benchmarks.zip',m['reference'],'exact' if m['exact'] else 'bound')
    def dense(prefix,dimlist,init):
        for i,(n,k) in enumerate(dimlist):
            sd=init+i; raw=io.random_data(n,k,sd)
            if prefix=='small' and i%2==1:raw+=raw.splitlines()[1]+b'\n'
            assert io.canonical(raw)[2] not in old
            io.write_case(a,f'{prefix}{i:03d}',raw,prefix,'dense','MT19937(%d)'%sd,io.dense_target(n,k),'GV4')
    dense('small',[(12,5),(21,8),(33,11),(64,13),(69,17),(90,13),(130,16),(181,18),(268,16),(410,15),(512,16)],623720000)
    dense('dev',DIMS,614590000)
    dense('val',DIMS*2,704123060)
    dense('tune',DIMS*3,838321760)
    # Subsequent groups are made by separate frozen scripts, not passed to the solver.
    Path('manifest.json').write_text(json.dumps(a,indent=2)+'\n')
    print(len(a),'unique codes')
if __name__=='__main__':make()
