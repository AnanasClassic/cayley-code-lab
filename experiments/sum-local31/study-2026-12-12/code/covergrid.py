"""Independent timed trials for finite exact threshold search. Standard-library only."""
import gzip,hashlib,itertools,json,os,random,socket,sys,subprocess,time
from pathlib import Path
import numstudy
from prepare import random_data,digest,canonical
from coveraudit import parse,gen,audit
METHODS='bz reduced same balanced classic hybrid optimal'.split()
BASE=802142103
def save(p,q):
    p.parent.mkdir(parents=True,exist_ok=True)
    s=json.dumps(q,sort_keys=True,separators=(',',':'))+'\n'
    if p.exists()and p.read_text()!=s:raise RuntimeError('refusing to alter '+str(p))
    p.write_text(s)
def setup(label,cases,seconds=3.,repeats=3,methods=METHODS,seed=985131434):
    rng=random.Random(seed)
    groups=[]
    for a in cases:
        for i in range(repeats):
            groups.append([a['id'],39124381+i,rng.sample(methods,len(methods))])
    rng.shuffle(groups)
    assert len({a['rref'] for a in cases})==len(cases)
    p=Path('results',label,'plan.json')
    save(p,dict(label=label,seconds=seconds,seed=seed,cases=cases,groups=groups,B=7))
    print(label,len(cases),len(groups),len(groups)*len(methods),digest(p.read_bytes()))
def generate():
    data=[]
    for j,(n,k,w)in enumerate(numstudy.grid()):
        raw=random_data(n,k,BASE+j);name=f'dp{j:04d}'
        data.append(dict(id=name,n=n,k=k,w=w,family='iid',t=numstudy.d0(n,k),source=BASE+j,sha=digest(raw),rref=canonical(raw)[2]))
    setup('grid',data)
def input_path(label,a):
    root=Path('results',label,'inputs')
    p=root/(a['id']+'.txt')
    if a['family']=='iid':
        raw=random_data(a['n'],a['k'],a['source'])
        assert digest(raw)==a['sha']
        root.mkdir(exist_ok=True,parents=True)
        if not p.exists():
            t=p.with_suffix(f'.{os.getpid()}.tmp');t.write_bytes(raw);t.replace(p)
        assert p.read_bytes()==raw
    else:
        p=Path('inputs',a['id']+'.txt')
        assert digest(p.read_bytes())==a['sha']
    return p
def run(label):
    folder=Path('results',label)
    plan=json.loads((folder/'plan.json').read_text())
    rank=int(os.environ.get('SLURM_PROCID',0));nt=int(os.environ.get('SLURM_NTASKS',1))
    cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    binary=os.environ.get('COVER_EXE','build/coverdense')
    host=dict(cpu=cpus,host=socket.gethostname(),rank=rank,slurm=os.getenv('SLURM_JOB_ID'),binary=digest(Path(binary).read_bytes()))
    meta={a['id']:a for a in plan['cases']}
    sec=plan['seconds'];B=plan['B']
    for j in range(rank,len(plan['groups']),nt):
        out=folder/f'{j:05d}.json.gz'
        if out.exists():
            assert json.loads(gzip.decompress(out.read_bytes()))['group']==plan['groups'][j]
            continue
        name,seed,methods=plan['groups'][j]
        a=meta[name]
        path=input_path(label,a)
        raw=path.read_bytes()
        info=gen(raw)
        assert info[0]==a['n']and len(info[2])==a['k']
        records={};summary=[];solved=set()
        for m in methods:
            assert digest(path.read_bytes())==a['sha']
            cmd=[binary,str(path),m,str(a['w']),str(B),str(sec)]
            t=time.monotonic()
            p=subprocess.run(cmd+[str(t),str(seed)],capture_output=True,timeout=sec+20,text=True)
            wall=time.monotonic()-t
            if p.returncode:raise ValueError((cmd,p.returncode,p.stderr[-500:],p.stdout[-500:]))
            row=parse(p.stdout);row.update(wall=wall)
            words=audit(info,row,m,seconds=sec)
            if row['status']!='timeout':
                assert row['inside']<=sec+.01
                solved.add((row['d'],tuple(sorted(words))))
            records[m]=row
            summary.append((m,row['status'],row['d'],row['cost'],round(wall,4)))
        assert len(solved)<=1,(name,seed,solved)
        r=dict(**host,group=plan['groups'][j],records=records)
        tmp=out.with_suffix('.tmp')
        tmp.write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),compresslevel=2,mtime=0));tmp.replace(out)
        print(j,name,seed,*summary,flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:generate()
    else:run(sys.argv[1])

