"""Verify the independently recovered systematic generator and all stored CCSDS words."""
from ccgen import gen
from pathlib import Path
from exact_run import digest
from standards import descriptors
from collections import Counter
import json,csv,hashlib,sys
# SHA256 of the row-major bytes of the generator block rows in CCSDS 231.1-O-1
# tables 2-1, 2-2, 2-3, excluding the implicit systematic identity. P. 2-3.
G=[
'7f4185e2d8b84eb754a0aa4d12f94c493aa593e658460086df716060a52e4a6b',
'6bb6b865fec313d4d060a16fcaeb98bb1a718f9bc86c3b8caf28c0a093768947',
'e3633cb59df8d8ebd9cd021b866cf277b4fb450402775810839cce2d50bb62bc']
def verify():
    catalog=json.load(open('public69.json'))
    for i in range(3):
        file,path,z=descriptors(catalog[40+i])
        raw=file.read_bytes();g,encoded=gen(raw)
        assert hashlib.sha256(bytes.fromhex(encoded)).hexdigest()==G[i]
        assert z==16<<i
    return file,path,raw,g,z
def check(raw,g,z,ids,w):
    n=len(g)*2
    assert 0<min(ids)<=max(ids)<=n and w==len(ids)==len(set(ids)) and w>0
    x=sum(1<<(j-1)for j in ids);assert x.bit_count()==w
    t=0
    for p in ids:
        if p<=len(g):t^=g[p-1]
    assert x==t
    assert not any((int(row[::-1],2)&x).bit_count()%2 for row in raw.splitlines())
    orb={tuple(sorted(((j-1)//z)*z+((j-1+t)%z)+1 for j in ids))for t in range(z)}
    return min(orb),len(orb)
def main(cut):
    file,path,raw,g,z=verify()
    checks=[]
    for limit in range(22,cut+1,2):
        f=Path(f'logs/ext042-{limit}.json')
        a=json.loads(f.read_text())
        assert a['code']=='ext042' and a['sector']=='z' and a['n']==512 and a['k']==256
        assert a['coverage_scope']=='full' and a['sectors_completed']==a['sectors_planned'] and a['sectors_completed']
        assert a['status']=='excluded' and a['last_excluded_cutoff']==a['cutoff']==limit
        assert a['kernel_even'] and a['witness']is None and a['symmetry']
        assert a['completed_frontier_tasks']==a['total_frontier_tasks']>0
        checks.append(dict(cap=limit,nodes=a['nodes'],tasks=a['total_frontier_tasks'],wall=a['wall_s'],threads=a['cores'],sha256=digest(f)))
    # Odd input column degrees imply an even kernel independently of any metadata.
    assert all(c.count(49)%2 for c in zip(*raw.splitlines()))
    runs=[];words={}
    for f in sorted(Path('results/ccsup').glob('*.log')):
        best=513;within=0;valid=False
        for line in f.read_text().splitlines():
            p=line.split()
            if p[0]=='S':valid=True;continue
            if p[0]not in ('W','Y'):continue
            sec=float(p[1]);w=int(p[2]);ids=list(map(int,p[3:]))
            assert 0<=sec<25 and w>cut
            if w<best:best=w;time=sec
            key,period=check(raw,g,z,ids,w)
            if w<=42:
                if key not in words:words[key]=dict(weight=w,support=key,period=period,hits=0)
                words[key]['hits']+=1;within+=1
        assert valid and best<=512
        runs.append(dict(method=f.stem,seed=7824758,seconds=25,best=best,first_best=time,hits=within,file=digest(f)))
    assert len(runs)==5
    status=dict(name=file.stem,file=digest(file),descriptor=digest(path),generator=G[-1],lower=cut+2,upper=min(d['best']for d in runs),checks=checks,runs=runs,orbits=sorted(words.values(),key=lambda d:d['weight']))
    Path("tables/CCSDS512.json").write_text(json.dumps(status,indent=2)+'\n')
    print(status['lower'],status['upper'],Counter(x['weight']for x in words.values()),[u['best']for u in runs])
if __name__=="__main__":main(int(sys.argv[1]))
