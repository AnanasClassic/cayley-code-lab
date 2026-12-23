"""Extra controls for the same per-instance measurement as qpanel.py."""
import qpanel as qp
from qpanel import *
if sys.platform=='darwin':
    # Match the C++ CLOCK_MONOTONIC epoch on Darwin during local QA.
    def now():return time.clock_gettime(time.CLOCK_MONOTONIC)
    qp.now=now
original=qp.native
def extra(bindir,path,spec,m,seed,sec):
    if m!='degree':return original(bindir,path,spec,m,seed,sec)
    start=now()
    h=path.read_bytes().splitlines();n=len(h[0]);w=[r.count(b'1')for r in h]
    if min(w)<2 or max(w)>32 or max(a.count(49)for a in zip(*h))>32:index=1
    else:index=2 if sum(w)<=3.25*n else 3
    solver=['','wide','impulse','temper'][index]
    call=[str(bindir/solver),str(path),spec[index],str(seed),str(sec),str(start)]
    proc=subprocess.run(call,capture_output=True,timeout=sec+25,text=True)
    wall=now()-start
    if proc.returncode:raise ValueError((path,call,proc.returncode,proc.stderr[-320:],proc.stdout[-300:]))
    events=[];counts=dict(chosen=spec[index],binary=solver)
    for line in proc.stdout.splitlines():
        p=line.split()
        if not p:continue
        if p[0]=='W':events.append([float(p[1]),int(p[2]),list(map(int,p[3:]))])
        if p[0]=='S':counts.update(zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),map(int,p[1:-1])))
    return events,counts,wall
qp.native=extra
def preflight(label):
    d,pl,a=getplan(label)
    root=P(os.environ.get('BINDIR','build'))
    rank=int(os.environ.get("SLURM_PROCID",0));nt=int(os.environ.get('SLURM_NTASKS',1))
    seen=set()
    for i,h in list(a.items())[rank::nt]:
        if not nt>1 and h['family'] in seen:continue
        seen.add(h['family'])
        path=P(pl['input'],i+'.txt');data=path.read_bytes()
        for m,spec in pl['methods'].items():
            if m in RW or m in CLASSIC or m in STIM:continue
            ev,c,t=extra(root,path,spec,m,300354,.106 if nt>1 else .043)
            verify(h,data,ev,t)
        print('native QA',i,flush=True)
if __name__=='__main__':
    name=sys.argv[1]
    if len(sys.argv)>2 and sys.argv[2]=='qa':preflight(name)
    else:
        preflight(name)
        qp.benchmark(name)

