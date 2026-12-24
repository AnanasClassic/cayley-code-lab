from suitecheck import *
from prepare import canonical,digest
import panorun as p
def origin(m):
    return 'shown' if m.startswith('q/')and int(m.split('/')[1])&256 else 'inputs'
def go(h,m,s,t):
    path=Path(origin(m),h+'.txt');directory=Path(os.environ['BINDIR'])
    path.read_bytes()
    start=p.l.clock()
    z=subprocess.run([str(directory/'veilsuite'),str(path),m,str(s),str(t),str(start)],capture_output=True,timeout=t+98,text=True)
    wall=p.l.clock()-start
    if z.returncode:raise ValueError((h,m,z.returncode,z.stderr[-500:],z.stdout[-400:]))
    events=p.l.parse(z.stdout);cnt=dict(chosen=m,source=origin(m))
    for ln in z.stdout.splitlines():
        x=ln.split()
        if not x:continue
        if x[0]=='S':cnt.update(zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),map(int,x[1:-1])))
        if x[0]=='B':cnt['moves']=list(map(int,x[1:]))
        if x[0]in('T','F','M','U','L'):cnt.setdefault('record',[]).append(x)
    assert cnt['bases']>0
    return events,cnt,wall
def qa(label):
    D=json.load(open('results/'+label+'/plan.json'))
    M=D['groups'][0][2]
    items=p.inputs(label)
    rank=int(os.environ.get('SLURM_PROCID',0));tasks=int(os.environ.get('SLURM_NTASKS',1))
    n=0
    for v in items[rank::tasks]:
        b=Path('shown',v['id']+'.txt').read_bytes()
        assert digest(b)==v['params']['shown'] and canonical(b)==(v['n'],v['r'],v['rref_sha256'])
    cases=[x['id']for j,x in enumerate(items)if j%30 in [0,14,29]]
    for h in cases[rank::tasks]:
        for m in M:
            w,rt,c=invoke(Path(origin(m),h+'.txt'),m,os.path.join(os.environ['BINDIR'],'veilsuite'),827890,12,7)
            assert c[0]>=1
            if origin(m)=='shown':assert int(rt[0][12])==5
            n+=1
    print('suite checks',rank,n,'OK',flush=True)
if __name__=="__main__":
    if len(sys.argv)>2:qa(sys.argv[1])
    else:
        p.run=go;p.runall(sys.argv[1])
