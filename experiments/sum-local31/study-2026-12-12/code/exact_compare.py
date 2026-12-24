"""Matched single-core EXCLUSION experiments, at a common cutoff, not discovery."""
from pathlib import Path
import os,json,hashlib,time,resource,socket,subprocess,sys,random
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def compare(label,methods,reps,cap):
    entries=json.loads(Path('qc/manifest.json').read_text())
    entries+=[z for z in json.loads(Path("qc/extra.json").read_text()) if z["name"] in ["K34","K35","K36"]]
    rank=int(os.environ.get("SLURM_PROCID",0));n=int(os.environ.get("SLURM_NTASKS",1))
    cpus=sorted(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else []
    if os.getenv("SLURM_JOB_ID"):
        if len(cpus)==n:
            os.sched_setaffinity(0,{cpus[rank]});cpus=sorted(os.sched_getaffinity(0))
        assert len(cpus)==1,cpus
    dest=Path('results',label);dest.mkdir(exist_ok=True,parents=True)
    jobs=[a for a in entries if a['prior']>=4]; jobs.sort(key=lambda t:(-t['prior'],-t['n']))
    for a in jobs[rank::n]:
        name=a['name'];f=Path('qc',name+'.txt');cut=a['prior']-2
        assert digest(f)==a['sha256']
        for rep in range(reps):
            order=methods.split(',');random.Random(f'1357-{name}-{rep}').shuffle(order)
            for m in order:
                target=dest/f'{name}-{m}-{rep}.json'
                if target.is_file():continue
                if m=='kasai':
                    path='exact-data/'+name+'.cpm'
                    cmd=['build/kasai','--input',path,'--output','build/proof-'+str(rank)+'.json','--mode','classical','--side','X','--max-weight',str(cut),'--threads','1','--quiet']
                elif m in ['branch','shrink','hybrid']:
                    path=str(f);cmd=['build/'+m,path,'3',str(cut),'3']
                    if m=='hybrid':
                        rows=[int(r,2)for r in f.read_text().splitlines()]
                        has4=any((x&y).bit_count()>1 for j,x in enumerate(rows)for y in rows[:j])
                        cmd=['build/branch' if has4 else 'build/pack',path,'3',str(cut),'3' if has4 else '31']
                elif m.startswith('qr'):
                    path='exact-data/'+name+'.json'
                    cmd=['build/qedist-cli','certify',path,'--sector','z','--threads','1','--cutoff',str(cut),'--protocol',m[2:],'--json']
                else:
                    path=str(f);cmd=['build/'+m,path,'012',str(cut)]
                b=digest(cmd[0]);idf=digest(path)
                t=time.monotonic();done=False;buf=''
                try:
                    p=subprocess.run(cmd,capture_output=True,text=True,timeout=cap)
                    wall=time.monotonic()-t;buf=p.stdout
                    if p.returncode!=0:raise RuntimeError((cmd,p.returncode,p.stderr[-1000:],p.stdout[-500:]))
                    if m=='kasai':
                        obj=json.loads(buf)
                        assert obj['complete'] and not obj['found'] and obj['max_weight']==cut and obj['n']==a['n'] and obj['stabilizer_rows']==0
                    elif m in ['branch','shrink','hybrid']:
                        assert buf.splitlines()[-1].split()[:2]==['EXCLUDED',str(cut)]
                    elif m.startswith('qr'):
                        obj=json.loads(buf)
                        if obj.get('last_excluded_cutoff',0)<cut or obj['status']!='excluded' or obj['coverage_scope']!='full' or obj['k']!=a['k'] or obj['sector']!='z':raise ValueError((cmd,buf[:600]))
                    else:assert buf.splitlines()[-1].split()[:2]==['LOWER',str(cut+2)]
                    done=wall<=cap
                except subprocess.TimeoutExpired as e:
                    wall=time.monotonic()-t
                    if e.stdout:buf=e.stdout.decode() if isinstance(e.stdout,bytes) else e.stdout
                result=dict(name=name,method=m,cap=cap,rep=rep,cutoff=cut,finished=done,cmd=cmd,output=buf,wall=wall,binary=b,rank=rank,cpu=cpus,job=os.getenv('SLURM_JOB_ID'),host=socket.gethostname(),input=idf)
                target.write_text(json.dumps(result)+'\n')
                print(name,m,cut,round(wall,4),done,flush=True)
if __name__=='__main__':compare(sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]))
