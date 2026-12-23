"""Matched one-core benchmark. A single gzip file per (matrix, seed) with every event."""
import launch as l,portfolio as pf
import time,os,json,gzip,sys,socket,subprocess
from pathlib import Path
from prepare import canonical
def inputs(label):
    a=json.loads(Path(label+'.json').read_text())
    for v in a:
        n=v['id'];l.META[n]=v
    return a
def materialize(label):
    for o in inputs(label):
        n=o['id'];l.matrix(n);p=Path('inputs',n+'.txt')
        data=p.read_bytes()
        assert canonical(data)==(o['n'],o['r'],o['rref_sha256'])
        rows=data.decode().splitlines();nnz=sum(r.count('1')for r in rows)
        with p.with_suffix('.mtx').open('w')as f:
            f.write('%%MatrixMarket matrix coordinate integer general\n')
            f.write(f'{len(rows)} {o["n"]} {nnz}\n')
            for i,r in enumerate(rows,1):f.writelines(f'{i} {j} 1\n'for j,d in enumerate(r,1)if d=='1')
    print('all input signatures and ranks verified',label)
def choose(path):
    h=path.read_bytes().splitlines();n=len(h[0]);w=[r.count(b'1')for r in h]
    if min(w)<2 or max(w)>32 or max(a.count(49)for a in zip(*h))>32:return pf.BASE
    return pf.I4 if sum(w)<=3.25*n else pf.XL
def select(m):
    if m.startswith('u-'):return'unified'
    if m.startswith('l-'):return'lanes'
    if m.startswith('sd-'):return'wide'
    if m.startswith(('mlp-','sum-','perm-','chain-')):return'search'
    if m.startswith('i-'):return'impulse'
    if m.startswith('xa-'):return'temper'
    raise ValueError(m)
def run(name,m,seed,sec):
    path=Path('inputs',name+'.txt')
    if m in l.Q:
        import qdist
        return qdist.run(path,m,seed,sec)
    if m.startswith('rw'):return l.native(name,seed,m,sec,0)
    directory=Path(os.environ['BINDIR'])
    start=l.clock()
    am=choose(path)if m=='degree'else m
    if m=='dilute':
        a=choose(path);am=pf.BASE if a==pf.BASE else pf.I4
    if m=='choice':
        a=choose(path);am=pf.BASE if a==pf.BASE else pf.XL
    if m in ('race','fifths'):
        if choose(path)!=pf.BASE:return pf.search(directory,path,m,seed,sec,start)
        am=pf.BASE
    binary=directory/select(am)
    cmd=[str(binary),str(path),am,str(seed),str(sec),str(start)]
    p=subprocess.run(cmd,capture_output=True,timeout=sec+15,text=True)
    wall=l.clock()-start
    if p.returncode:raise ValueError((cmd,p.returncode,p.stderr[-500:],p.stdout[-500:]))
    events=l.parse(p.stdout)
    counts=dict(chosen=am)
    for ln in p.stdout.splitlines():
        x=ln.split()
        if not x:continue
        if x[0]=='S':counts.update(zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),map(int,x[1:-1])))
        if x[0]=='B':counts['moves']=list(map(int,x[1:]))
        if x[0] in ('T','F','M','U','L'):counts.setdefault('record',[]).append(x)
    assert counts['bases']>0,(name,m,counts)
    return events,counts,wall
def optimum(name,w):
    if w==1:return True
    # A verified pair and no zero column establish distance two.
    if w!=2:return False
    rows=l.matrix(name);covered=0
    for v in rows:covered|=v
    return covered==(1<<l.META[name]['n'])-1
def runall(label,part='run'):
    meta=inputs(label);dest=Path('results',label)
    plan=json.loads((dest/'plan.json').read_bytes());sec=plan['seconds']
    rank=int(os.environ.get('SLURM_PROCID',0));tasks=int(os.environ.get('SLURM_NTASKS',1))
    cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    binaries={p.name:l.digest(p) for p in Path(os.environ['BINDIR']).iterdir()if p.is_file()}
    if Path('build/rw').exists():binaries['rw']=l.digest('build/rw')
    host=dict(cpu=cpus,host=socket.gethostname(),rank=rank,slurm=os.getenv('SLURM_JOB_ID'),binaries=binaries)
    methods=sorted(plan['groups'][0][2])
    if set(methods)&l.Q:
        import qdist
        qdist.equivalence(Path('inputs/small001.txt'))
    if part=='check':
        cases={}
        for x in meta:cases[x['family']]=x['id']
        for name in list(cases.values())[rank::tasks]:
            for m in methods:
                e,c,t=run(name,m,1324612,.25)
                assert e,(name,m,c,t)
                l.verify(name,e)
            print('test',name,len(methods),flush=True)
        return
    for j in range(rank,len(plan['groups']),tasks):
        name,i,order=plan['groups'][j];assert sorted(order)==methods
        dst=dest/f'{j:05d}.json.gz'
        if dst.exists():
            o=json.loads(gzip.decompress(dst.read_bytes()))
            assert (o['name'],o['seed'],[v['method'] for v in o['rows']])==(name,i,order)
            for x in o['rows']:l.verify(name,x['events'])
            continue
        l.matrix(name);path=Path('inputs',name+'.txt');rows=[]
        for m in order:
            path.read_bytes()
            if m.startswith('rw'):path.with_suffix('.mtx').read_bytes()
            t0=time.time();ev,counts,wall=run(name,m,i,sec)
            l.verify(name,ev)
            assert ev and ev[0][0]<sec and (wall>=sec*.97 or optimum(name,ev[-1][1])),(name,i,m,ev[-1:],wall)
            rows.append(dict(method=m,started=t0,counts=counts,wall=wall,events=ev))
        obj=dict(**host,name=name,seed=i,rows=rows)
        tmp=dst.with_suffix('.tmp');tmp.write_bytes(gzip.compress(json.dumps(obj,separators=(',',':')).encode(),compresslevel=5));tmp.replace(dst)
        print(j,name,i,*(x['events'][-1][1] for x in rows),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='prepare':materialize(sys.argv[2])
    else:runall(*sys.argv[1:])
