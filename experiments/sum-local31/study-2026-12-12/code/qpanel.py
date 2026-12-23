"""Common CPU protocol for public and new binary H. No outcome-dependent resampling."""
import os,sys,hashlib,time,csv,json,random,gzip,subprocess,socket
from pathlib import Path
from prepare import canonical,digest
from time import monotonic as now
P=Path
RW={'rw0':(0,0),'rw5':(5,0),'rwA0':(-1,0),'rwAuto':(-1,-1)}
CLASSIC=['QDistRndMW','QDistEvol','BP-OSD','Sisyphus']
STIM=['GEStim','CCStim','UEStim']
NAT={'SD':('wide','sd-0-14-4-50-0'),'SUM':('modelwide','sum-0-15-4'),'MLP':('modelwide','mlp-0-15-4'),'RL':('modelwide','rl'),'lookahead':('modelwide','joint')}
def algorithms():
    a=json.load(open('results/matlong/plan.json'))['methods']
    d=dict(RW)
    d.update({k:k for k in CLASSIC+STIM})
    d.update(NAT)
    d.update({k:('geosearch',a[k]) for k in ['part','support','local','whole']})
    return d
def market(path,data):
    lines=data.decode().splitlines();nnz=sum(r.count('1')for r in lines)
    s=["%%MatrixMarket matrix coordinate integer general",f"{len(lines)} {len(lines[0])} {nnz}"]
    for i,r in enumerate(lines,1):s.extend(f"{i} {j} 1"for j,d in enumerate(r,1)if d=='1')
    b=('\n'.join(s)+'\n').encode()
    path=path.with_suffix(".mtx")
    if path.exists():assert path.read_bytes()==b
    else:
        tmp=path.with_suffix('.mtx.tmp'+str(os.getpid()));tmp.write_bytes(b);tmp.replace(path)
def getplan(label):
    D=P('results',label)
    plan=json.load(open(D/'plan.json'))
    rows=json.load(open(label+'.json'));a={r['id']:r for r in rows}
    assert len(rows)==len(a)==len({r['rref_sha256']for r in rows})
    assert {g[0]for g in plan['groups']}==set(a)
    return D,plan,a
def prepare(label):
    d,pl,a=getplan(label)
    for i,r in a.items():
        path=P(pl['input'],i+'.txt');b=path.read_bytes()
        assert digest(b)==r['sha256']
        assert canonical(b)==(r['n'],r['n']-r['k'],r['rref_sha256'])
        market(path,b)
    print('inputs checked and available',label,len(a),flush=True)
def verify(h,data,events,wall):
    assert digest(data)==h['sha256'] and wall>0
    rows=[int(s[::-1],2)for s in data.splitlines()]
    n=h['n'];prev=n+1;last=0.
    for t,w,s in events:
        assert 0<w==len(s)==len(set(s))<prev and min(s)>=1 and max(s)<=n and last<=t<=wall+.00002,(h['id'],t,w,s[:10],prev,last,wall)
        x=sum(1<<(j-1)for j in s)
        assert not any((v&x).bit_count()%2 for v in rows),(h['id'],s)
        prev=w;last=t
    return True
def native(bindir,path,spec,m,seed,sec):
    env={**os.environ};env.pop('VALIDATE',None);env.pop("ROUNDS",None)
    if m in RW:
        k,opt=spec
        start=now();cmd=[str(bindir/'rw'),'method=1','finH='+str(path.with_suffix('.mtx')),'steps=1000000000','wmin=1','wmax=0','threads=1','min_hits=0',f'seed={seed}',f'pairs={k}',f'rw_opt={opt}','debug=0',f'timeout={sec}']
        env['STUDY_CLOCK']=str(start)
    else:
        binary,rule=spec
        start=now();cmd=[str(bindir/binary),str(path),rule,str(seed),str(sec),str(start)]
    try:proc=subprocess.run(cmd,capture_output=True,env=env,timeout=sec+25,text=True)
    except subprocess.TimeoutExpired as e:raise RuntimeError(('overrun',path,m,sec,e.stdout[-130:]if e.stdout else None))
    wall=now()-start
    if proc.returncode:raise ValueError((path,cmd,proc.returncode,proc.stderr[-320:],proc.stdout[-300:]))
    events=[];counts={}
    for line in proc.stdout.splitlines():
        p=line.split()
        if not p:continue
        if p[0]=='W':events.append([float(p[1]),int(p[2]),list(map(int,p[3:]))])
        if p[0]=='S'and m not in RW:
            counts.update(zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),map(int,p[1:-1])))
        if p[0]in ('T','F','U','M','L','B') and m not in RW:counts.setdefault("trace",[]).append(p)
    if m in RW:counts['last']=proc.stdout.splitlines()[-1][-300:]if proc.stdout.strip() else ""
    if proc.stderr:counts['remark']=proc.stderr[-256:]
    return events,counts,wall
def run(path,h,seed,m,pl,root,override=None):
    spec=pl['methods'][m];sec=override or pl['seconds']
    data=path.read_bytes()
    if m in RW:path.with_suffix('.mtx').read_bytes()
    import qdist,qecmethods as qm
    before=time.time()
    if m in STIM:e,c,t=qm.stim(path,m,seed)
    elif m in qdist_methods:e,c,t=qdist.run(path,m,seed,sec)
    elif m=='Sisyphus':e,c,t=qm.side(path,seed,sec,trials=8000000)
    elif m=='BP-OSD':e,c,t=qm.bp(path,seed,sec)
    else:e,c,t=native(root,path,spec,m,seed,sec)
    verify(h,data,e,t)
    if m not in STIM and t<.95*sec:
        ok=(m in ('part','support','local','whole')and h['k']<=20)or (e and e[-1][1]<=2)
        assert ok,(m,h['id'],t,sec,str(c)[:240])
    eligible=[x for x in e if x[0]<=sec]
    return dict(method=m,started=before,wall=t,events=e,counts=c,on_time=len(eligible))
qdist_methods={'QDistRndMW','QDistEvol'}
def benchmark(label,qa=False):
    import qwarm
    d,plan,meta=getplan(label)
    rank=int(os.environ.get("SLURM_PROCID",0));nt=int(os.environ.get("SLURM_NTASKS",1))
    cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    root=P(os.environ['BINDIR'])
    binaries={p:digest((root/p).read_bytes())for p in ['geosearch','modelwide','wide','rw']}
    t0=now();info=qwarm.check(P('inputs/H-102.txt'))
    print('warm',rank,cpus,round(now()-t0,3),flush=True)
    base=dict(cpu=cpus,host=socket.gethostname(),rank=rank,slurm=os.environ['SLURM_JOB_ID'],
       allocation=root.name,tasks=nt,binaries=binaries,warmup_info=info,plan_sha=digest((d/'plan.json').read_bytes()))
    if qa:
        # No private panel ever participates in this preflight.
        assert label=='web171'
        for i,h in list(meta.items())[rank::nt]:
            path=P(plan['input'],i+'.txt')
            for m in ['rw0','rw5','rwA0','rwAuto','part','local','MLP','SUM','SD','QDistRndMW','QDistEvol','Sisyphus']:
                r=run(path,h,6000183,m,plan,root,override=.195)
                assert r['events'] or r['wall']>=.195,(i,m)
            print('QA',i,flush=True)
        return
    for j in range(rank,len(plan['groups']),nt):
        i,seed,order=plan['groups'][j];h=meta[i];path=P(plan['input'],i+'.txt')
        target=d/f'{j:05d}.json.gz'
        if target.exists():
            u=json.load(gzip.open(target))
            assert (u['name'],u['seed'],[x['method']for x in u['rows']])==(i,seed,order)
            assert u['plan_sha']==base['plan_sha']
            continue
        r=[run(path,h,seed,m,plan,root)for m in order]
        out=dict(**base,name=i,seed=seed,rows=r)
        tmp=target.with_suffix('.tmp'+str(os.getpid()));tmp.write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),compresslevel=5));tmp.replace(target)
        print('complete',j,i,rank,len(r),flush=True)
if __name__=='__main__':
    if len(sys.argv)>2 and sys.argv[2]=='materialize':prepare(sys.argv[1])
    else:benchmark(sys.argv[1],len(sys.argv)>2 and sys.argv[2]=='qa')
