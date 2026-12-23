import os,time,hashlib,sys,json,socket,subprocess
from pathlib import Path
from exact_run import digest
def run(tag='k48',sec=600,offset=0):
    rank=int(os.environ.get("SLURM_PROCID",0));n=int(os.environ.get("SLURM_NTASKS",1))
    cpus=sorted(os.sched_getaffinity(0))
    if len(cpus)==n:os.sched_setaffinity(0,{cpus[rank]});cpus=sorted(os.sched_getaffinity(0))
    assert len(cpus)==1
    dest=Path("results",tag);dest.mkdir(exist_ok=True,parents=True)
    modes=['sa-13-12-4-50-1','sa-14-12-6-50-1','sa-15-12-6-50-1','sa-13-11-8-50-0',
           'sc-13-12-4-50-1','sc-14-12-6-48-1','sd-13-11-4-48-1','sd-14-12-8-50-1',
           'sd-12-12-6-55-1','sd-15-11-4-50-0','sa-14-13-12-50-0','sd-13-12-8-40-1']
    idx=rank+offset;method=modes[idx%len(modes)]; seed=18891120+idx
    if os.getenv('KMETHODS'):modes=os.environ['KMETHODS'].split(',');method=modes[rank%len(modes)]
    h=Path('qc/K48.txt')
    assert digest(h)==next(a for a in json.load(open('qc/extra.json')) if a['name']=='K48')['sha256']
    rows=[int(r[::-1],2) for r in h.read_bytes().splitlines()]
    out=dest/f'{idx:03d}.json'
    if out.exists():raise ValueError(out)
    exe=os.environ.get('KEXE','build/wide')
    cmd=['stdbuf','-oL',exe,str(h),method,str(seed),str(sec)]
    birth=time.clock_gettime(time.CLOCK_MONOTONIC);cmd+=[str(birth)]
    z=subprocess.Popen(cmd,text=True,stdout=subprocess.PIPE,env={**os.environ,"TIES":'46'})
    ev=[];ct=[];best=585
    for line in z.stdout:
        p=line.split()
        if p[0] in ('W','Y'):
            w=int(p[2]); a=list(map(int,p[3:]))
            assert 0<w==len(a)==len(set(a)) and min(a)>0 and max(a)<=584
            x=sum(1<<(i-1) for i in a)
            assert all((v&x).bit_count()%2==0 for v in rows)
            assert float(p[1])<=sec
            ev.append([float(p[1]),w,a])
            if w<best or w<=46:
                print(idx,method,p[0],p[1],w,*a if w<=46 else [],flush=True)
            best=min(w,best)
        if p[0]=='S':ct=list(map(int,p[1:-1]))
    assert z.wait()==0 and ev and ct
    t=time.clock_gettime(time.CLOCK_MONOTONIC)-birth
    out.write_text(json.dumps(dict(job=os.getenv('SLURM_JOB_ID'),host=socket.gethostname(),cpu=cpus,cmd=cmd,seed=seed,method=method,wall=t,events=ev,counts=ct,binary=digest(exe),input=digest(h)))+'\n')
    print('done',idx,method,best,ct[0],flush=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
